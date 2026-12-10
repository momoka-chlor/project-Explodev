#pragma once
#include "../adaptive_mesh.hpp"
#include "../star.hpp"
#include <limits>
#include <numeric>
namespace star::numerics::mesh {
struct PlanInput {std::vector<double> dq,radius,csound,velocity,gradr,grada,delta_gval_max;std::vector<std::vector<double>> gvals;std::vector<unsigned char> is_xa,is_logT,block_merge,crystal_boundary;double center_radius=0.,mesh_delta_coeff=1.;};
struct PlanResult {std::vector<double> xq,dq;std::vector<int> comes_from,which_gval;};
struct NextWidth {double dq;int which_gval;};
inline NextWidth pick_next_dq(const PlanInput& in,const MeshControls& c,const std::vector<double>& xq,int k_old,int k_new,double start,double previous,double next_dq_max,double max_dq_cntr,double min_dq_for_xa){
 const int n=int(in.dq.size());double fallback=k_new==0?std::min(1.,std::sqrt(c.min_dq)):k_new<20?std::min(1.-start,10.*previous):1.-start;
 if(k_old==n-1){double result=std::max(c.min_dq,1.-start-max_dq_cntr);for(int i=1;i<=10;++i)if(1.-start<=max_dq_cntr*i){result=(1.-start)/i;break;}return {result,-1};}
 double best=std::numeric_limits<double>::infinity();int which=-1;
 for(size_t j=0;j<in.gvals.size();++j){double candidate=pick1_dq(xq,in.dq,in.gvals[j],in.delta_gval_max,k_old,start,next_dq_max,fallback,c.min_dq,min_dq_for_xa,c.min_dq_for_logT,c.max_num_subcells,in.is_xa[j],in.is_logT[j]);if(candidate<best){best=candidate;which=int(j);}}
 return {std::max(c.min_dq,std::min(fallback,best)),which};
}
inline PlanResult do_mesh_plan(PlanInput in,const MeshControls& c){
 const int n=int(in.dq.size());if(n<2||in.radius.size()!=in.dq.size()||in.csound.size()!=in.dq.size()||in.gradr.size()!=in.dq.size()||in.grada.size()!=in.dq.size()||in.delta_gval_max.size()!=in.dq.size()||in.block_merge.size()!=in.dq.size()-1||in.is_xa.size()!=in.gvals.size()||in.is_logT.size()!=in.gvals.size()||(!in.velocity.empty()&&in.velocity.size()!=in.dq.size())||(!in.crystal_boundary.empty()&&in.crystal_boundary.size()!=in.dq.size()-1))throw std::invalid_argument("mesh planner dimensions");
 for(const auto& g:in.gvals)if(g.size()!=in.dq.size())throw std::invalid_argument("gval dimensions");
 const double max_dq=c.max_dq*in.mesh_delta_coeff,max_surface=c.max_surface_cell_dq*in.mesh_delta_coeff,min_surface=c.min_surface_cell_dq*in.mesh_delta_coeff,max_center=std::max({1e-20,c.max_center_cell_dq*in.mesh_delta_coeff,.75*in.dq.back()});
 if(max_dq<c.min_dq||max_surface<c.min_dq||c.max_center_cell_dq*in.mesh_delta_coeff<c.min_dq||c.max_num_subcells<1)throw std::domain_error("mesh planner invalid dq controls");
 const int min_k=c.mesh_min_k_old_for_split<0?n+c.mesh_min_k_old_for_split:c.mesh_min_k_old_for_split,max_k=c.mesh_max_k_old_for_split<0?n+c.mesh_max_k_old_for_split:c.mesh_max_k_old_for_split;
 std::vector<double> xq(n+1,0.);for(int i=0;i<n-1;++i){if(!(in.dq[i]>0.&&std::isfinite(in.dq[i])))throw std::domain_error("nonpositive cell mass");xq[i+1]=xq[i]+in.dq[i];if(!(xq[i+1]>xq[i]))throw std::domain_error("xq roundoff");}
 if(!(xq[n-1]<1.))throw std::domain_error("center cell mass exhausted");in.dq.back()=1.-xq[n-1];xq.back()=1.;
 const double min_dr_star=c.mesh_min_dr_div_dRstar*(in.radius.front()-in.center_radius);
 auto radius_inner=[&](int k){return k<n-1?in.radius[k+1]:in.center_radius;};
 auto can_split=[&](int k,double next,double remaining){const double outer=in.radius[k],inner=radius_inner(k),dr=outer-inner;
  if((k<n-1&&std::log(outer/inner)<2*c.mesh_min_dlnR)||dr<2*c.mesh_min_dr_div_cs*in.csound[k])return false;
  if(std::max(next,remaining)<std::max(c.min_dq_for_split,2*c.min_dq))return false;if(remaining>0.&&next>.99*remaining)return false;
  if(k<n-1){const double new_dr=dr*next/in.dq[k];if(new_dr<2*c.mesh_min_dr_div_cs*in.csound[k]||new_dr<2*min_dr_star)return false;if(c.mesh_min_dlnR>0.&&std::log((inner+new_dr)/inner)<2*c.mesh_min_dlnR)return false;}return true;};
 auto hydro_blocks=[&](int k,int boundary){if(!c.use_hydro_merge_limits_in_mesh_plan||in.velocity.empty())return false;auto flow=[&](int j){return in.velocity[j]*in.radius[j]*in.radius[j];};const bool check=!c.merge_amr_du_div_cs_limit_only_for_compression||flow(boundary)>flow(boundary-1)||(boundary>1&&flow(boundary-1)>flow(boundary-2));if(!check)return false;const int cs=boundary==n-1?n-1:boundary-1;double ratio=std::abs(in.velocity[boundary]-in.velocity[boundary-1])/in.csound[cs];return ratio>c.merge_amr_max_abs_du_div_cs&&(!c.merge_amr_inhibit_at_jumps||in.dq[k]>=c.min_dq);};
 PlanResult out;out.xq.push_back(0.);auto capacity=[&](){if(c.max_allowed_nz>0&&int(out.dq.size())>=c.max_allowed_nz)throw std::domain_error("max_allowed_nz exceeded");};int k=0;
 for(;;){capacity();const int init=k,kn=int(out.dq.size());const double start=out.xq.back(),maximum=kn==0?max_surface:out.dq.back()*c.mesh_max_allowed_ratio;
  const double xa_floor=in.gradr[k]>in.grada[k]&&c.min_dq_for_xa_convective>0.?c.min_dq_for_xa_convective:c.min_dq_for_xa;
  auto choice=pick_next_dq(in,c,xq,k,kn,start,kn?out.dq.back():0.,maximum,max_center,xa_floor);double next=choice.dq,remaining=xq[k+1]-start;
  if(next<remaining&&!can_split(k,next,remaining))next=remaining;
  if(next>max_dq&&start==xq[k])for(int i=n-1;i>k;--i)if(xq[i]-start<=max_dq){next=xq[i]-start;break;}
  if(next>max_dq)next=xq[k]+in.dq[k]-start;if(kn==0&&next>max_surface)next=max_surface;if(k==0&&next<min_surface)next=min_surface;
  double end=start+next;if(end>1.-c.min_dq){end=(1.+start)*.5;if(k<n-1&&xq[k+1]>end)end=xq[k+1];next=end-start;}
  if(k<n-1){int successor=k;
   if(start==xq[k]&&next>in.dq[k]-c.min_dq*.5){if(!c.mesh_ok_to_merge||k+1<min_k||k+1>max_k)successor=k+1;else{if(next>1.5*in.dq[k]){next*=.9;end=start+next;}const int max_merge=kn==0?c.max_num_merge_surface_cells:c.max_num_merge_cells;const int end_k=std::min(n-1,k+max_merge);successor=end_k;
     for(int j=k+1;j<=end_k;++j){if(hydro_blocks(k,j)||in.block_merge[j-1]||(!in.crystal_boundary.empty()&&in.crystal_boundary[j-1])){successor=j-1;break;}if(end<=xq[j]+c.min_dq*.5){successor=std::max(k+1,j-1);break;}}}
    successor=std::max(successor,k+1);end=xq[successor];next=end-start;}
   else if(end>=xq[k+1]-c.min_dq*.5){successor=k+1;end=xq[successor];next=end-start;}
   if(end==xq[successor]){bool force=in.dq[k]<c.min_dq;
    if(!force&&c.merge_if_dlnR_too_small){if(start<=xq[k]&&std::log(in.radius[k]/in.radius[successor])<c.mesh_min_dlnR)force=true;else if(successor==n-1&&in.center_radius>0.)force=std::log(in.radius[successor]/in.center_radius)<c.mesh_min_dlnR;}
    if(!force&&c.merge_if_dr_div_cs_too_small){if(start<=xq[k]&&in.radius[k]-in.radius[successor]<c.mesh_min_dr_div_cs*in.csound[k])force=true;else if(successor==n-1)force=in.radius[successor]-in.center_radius<c.mesh_min_dr_div_cs*in.csound[successor];}
    if(!force&&c.merge_if_dr_div_dRstar_too_small){if(start<=xq[k]&&in.radius[k]-in.radius[successor]<min_dr_star)force=true;else if(successor==n-1)force=in.radius[successor]-in.center_radius<min_dr_star;}
    if(force){++successor;end=xq[successor];next=end-start;}}k=std::min(successor,n-1);}
  const bool done=1.-start<max_center||1.-end<c.min_dq;if(done){end=1.;next=end-start;}
  if(!(end>start&&end<=1.&&next>0.&&std::isfinite(next)))throw std::domain_error("pick_new_points no progress");out.dq.push_back(next);out.comes_from.push_back(init);out.which_gval.push_back(choice.which_gval);out.xq.push_back(end);if(done||end==1.)break;while(k<n-1&&xq[k+1]<=end)++k;}
 auto split=[&](size_t j){capacity();const int parent=out.comes_from[j];double end=out.xq[j+1],middle=out.xq[j]+out.dq[j]*.5;int next_parent=parent;double left=out.dq[j]*.5,right=left;
  const bool merger=out.xq[j]==xq[parent]&&out.dq[j]>in.dq[parent]+c.min_dq*1e-3;
  if(merger){const auto last=std::lower_bound(xq.begin()+parent+1,xq.end(),end);if(last==xq.end()||*last!=end)throw std::domain_error("split1 merged cell end mismatch");const int final_parent=int(last-xq.begin())-1;if(final_parent>parent){int at=final_parent;for(int kk=parent+1;kk<=final_parent;++kk)if(xq[kk]>=middle){at=xq[kk]-middle<middle-xq[kk-1]?kk:kk-1;break;}at=std::max(parent+1,at);middle=xq[at];next_parent=at;left=std::accumulate(in.dq.begin()+parent,in.dq.begin()+at,0.);right=std::accumulate(in.dq.begin()+at,in.dq.begin()+final_parent+1,0.);}}
  if(!(middle>out.xq[j]&&middle<end))throw std::domain_error("split1 nonpositive width");if(next_parent==parent)while(next_parent<n-1&&middle>xq[next_parent+1])++next_parent;
  out.dq[j]=left;out.dq.insert(out.dq.begin()+j+1,right);out.xq.insert(out.xq.begin()+j+1,middle);out.comes_from.insert(out.comes_from.begin()+j+1,next_parent);const int g=out.which_gval[j];out.which_gval.insert(out.which_gval.begin()+j+1,g);};
 if(min_k<=1)while(out.dq.front()>std::max({max_surface,2*c.min_dq,c.min_dq_for_split}))split(0);const double ratio=c.mesh_max_allowed_ratio;
 if(out.dq.size()>1)for(;;){if(min_k<=1&&out.dq[0]>ratio*out.dq[1]&&can_split(0,out.dq[0],0.)){split(0);continue;}bool done=true;
  for(size_t j=1;j+1<out.dq.size();){const int parent=out.comes_from[j];if(parent+1<=max_k&&parent+1>=min_k&&can_split(parent,out.dq[j],0.)&&(out.dq[j]>max_dq||out.dq[j]>ratio*out.dq[j+1]||out.dq[j]>ratio*out.dq[j-1])){split(j);done=false;}else ++j;}if(done)break;done=true;
  for(int j=int(out.dq.size())-2;j>=1;){if(can_split(out.comes_from[j],out.dq[j],0.)&&(out.dq[j]>ratio*out.dq[j+1]||out.dq[j]>ratio*out.dq[j-1])){split(j);done=false;++j;}else --j;}if(done)break;}
 if(out.xq.size()!=out.dq.size()+1||out.dq.size()!=out.comes_from.size())throw std::logic_error("mesh bookkeeping failure");return out;
}
}
