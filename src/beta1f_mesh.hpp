#pragma once
#include "star.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>
namespace star::beta1f {
// Local resolution budget at the base of H-rich convective envelopes.
inline std::vector<double> envelope_boundary_widths(const std::vector<double>& q,
 const std::vector<unsigned char>& conv,const std::vector<double>& hydrogen,double core_q,double mesh_delta,double sensitivity,
 const std::vector<double>& activity, std::vector<int>& bases){
 const int n=int(conv.size());std::vector<double> w(n,std::numeric_limits<double>::infinity());
 if(q.size()!=size_t(n+1)||hydrogen.size()!=size_t(n)||n<2)return w;
 if(!activity.empty()&&activity.size()!=conv.size())throw std::invalid_argument("envelope activity size");
 for(int b=1;b<n;++b){
  if(conv[b-1]||!conv[b]||q[b]>.98||q[b]<core_q||hydrogen[b]<.1)continue;
  int end=b;while(end<n&&conv[end]&&hydrogen[end]>=.1)++end;
  if(q[end]<.9)continue;
  // Let the extra spatial resolution fade as the connected mixed mass
  // and the transported heat vanish. The ordinary mesh monitors stay active.
  const double width=q[end]-q[b];
  const double mass_weight=std::clamp(width/.02,0.,1.);
  const double heat_weight=activity.empty()?1.:std::clamp(
      *std::max_element(activity.begin()+b,activity.begin()+end)/.1,0.,1.);
  const double strength=mass_weight*heat_weight;
  if(strength==0.)continue;
  bases.push_back(b);
  const double span=std::clamp(.5*(q[b]-core_q),.002,.02);
  const double cap=std::max(1e-5,span/8.*std::clamp(std::sqrt(mesh_delta/.75),.8,1.6)/sensitivity);
  const int first=static_cast<int>(std::upper_bound(q.begin(),q.end(),q[b]-span)-q.begin())-1;
  for(int i=std::max(0,first);i<n&&q[i]<q[b]+span;++i){
   // Apply the tightest cap over the overlap. A boundary-adjacent
   // coarse cell has zero distance even if its centre is far away.
   const double distance=std::max({0.,q[i]-q[b],q[b]-q[i+1]});
   const double taper=std::clamp(2.*(1.-distance/span),0.,1.);
   if(taper>0.)w[i]=std::min(w[i],cap/(strength*taper));
  }
 }
 return w;
}

// Only a thin, detached, quiet H shell close to a deep H-rich envelope
// needs this extra look-ahead. Widths are fractional mass; mass_solar is
// supplied explicitly to distinguish a narrow shell from a broad burning region.
// Always protect the two cells sharing the convective face, even if a coarse
// cell centre lies outside the refinement window.
inline std::vector<double> rgb_shell_envelope_widths(const std::vector<double>& q,
 const std::vector<unsigned char>& conv,const std::vector<double>& hydrogen,
 const std::vector<double>& power,double mass_solar,double sensitivity){
 const int n=int(conv.size());std::vector<double> w(n,std::numeric_limits<double>::infinity());
 if(n<3||q.size()!=size_t(n+1)||hydrogen.size()!=size_t(n)||power.size()!=size_t(n)||!(mass_solar>0.))return w;
 double sum=0.;for(double p:power)sum+=std::max(0.,p);
 if(!(sum>0.))return w;
 double lo=-1.,hi=-1.,cum=0.;
 for(int i=0;i<n;++i){const double p=std::max(0.,power[i]);
  auto quant=[&](double f,double& x){if(x<0.&&p>0.&&cum+p>=f*sum)x=q[i]+(q[i+1]-q[i])*(f*sum-cum)/p;};
  quant(.1,lo);quant(.9,hi);cum+=p;
 }
 const double span=hi-lo;
 if(!(lo>0.&&span>0.&&span*mass_solar<=.001))return w;
 for(int b=1;b<n;++b){
  if(conv[b-1]||!conv[b]||hydrogen[b]<.1||q[b]<lo)continue;
  int end=b;while(end<n&&conv[end])++end;
  if(q[end]<.9)continue;
  const double gap=std::max(0.,q[b]-hi);
  if(gap*mass_solar>.03)continue;
  const double cap=std::max(2.e-5/mass_solar,
     std::clamp(std::max(gap/8.,span/4.),span/4.,2.*span)/std::clamp(std::sqrt(sensitivity/3.),.7,1.5));
  const double band=std::max(4.*cap,2.*span);
  for(int i=b-1;i>=0&&q[i+1]>q[b]-band;--i)w[i]=std::min(w[i],cap);
  for(int i=b;i<n&&q[i]<q[b]+band;++i)w[i]=std::min(w[i],cap);
 }
 return w;
}

// Resolve the top of a connected, centrally burning helium convection zone.
// A mass-based window works even when both sides are still nearly homogeneous.
inline void limit_helium_core_boundary(const std::vector<double>& q, int boundary,
                                      double mesh_delta, double sensitivity,
                                      std::vector<double>& widths) {
    if (boundary < 1 || static_cast<size_t>(boundary + 1) >= q.size()) return;
    const double edge = q[boundary];
    const double span = std::min(.015, .2 * edge);
    const double cap = span / (3. * std::sqrt(sensitivity)) *
        std::clamp(std::sqrt(mesh_delta / 3.), .7, 1.4);
    auto it = std::upper_bound(q.begin(), q.end(), edge - span);
    for (size_t i = size_t(it - q.begin() - 1); i < widths.size() && q[i] < edge + span; ++i) {
        const double distance = std::abs(.5 * (q[i] + q[i+1]) - edge);
        const double taper = std::clamp(2. * (1. - distance / span), 0., 1.);
        if (i + 1 == size_t(boundary) || i == size_t(boundary))
            widths[i] = std::min(widths[i], cap);
        else if (taper > 0.)
            widths[i] = std::min(widths[i], cap / taper);
    }
}

// Centre-to-surface:  monitor budgets, composition-only floor,
// geometric split guard, merge-before-split. No recursive ratio propagation.
inline std::vector<double> plan(const std::vector<double>& q,const std::vector<double>& r,
 const std::vector<std::vector<double>>& g,const std::vector<double>& tol,
 const std::vector<unsigned char>& keep,const std::vector<unsigned char>& conv,
 const MeshControls& c,
 const std::vector<double>& hydrogen={},double h_jump=.03,
 const std::vector<double>& h_power_fraction={},
 const std::vector<double>& h_cell_max_width={},
 const std::vector<double>& boundary_width={}){
 const int n=int(q.size())-1;
 if(n<2||r.size()!=q.size()||tol.size()!=size_t(n)||keep.size()!=size_t(n-1)||conv.size()!=size_t(n)||g.size()<3)throw std::invalid_argument("F mesh sizes");
 for(const auto& a:g){
  if(a.size()!=size_t(n))throw std::invalid_argument("F monitor size");
  if(!std::all_of(a.begin(),a.end(),[](double value){return std::isfinite(value);}))
   throw std::domain_error("nonfinite F monitor");
 }
 for(int i=0;i<n;++i)
  if(!(std::isfinite(q[i+1])&&std::isfinite(r[i+1])&&q[i+1]>q[i]&&r[i+1]>r[i]&&
       std::isfinite(tol[i])&&tol[i]>0.))
   throw std::domain_error("invalid F coordinates or tolerance");
 if(!hydrogen.empty()&&(hydrogen.size()!=size_t(n)||!(h_jump>0.)))throw std::invalid_argument("H monitor size");
 if(!h_power_fraction.empty()&&h_power_fraction.size()!=size_t(n))throw std::invalid_argument("H power size");
 if(!h_cell_max_width.empty()&&h_cell_max_width.size()!=size_t(n))throw std::invalid_argument("H front width size");
 if(!boundary_width.empty()&&boundary_width.size()!=size_t(n))throw std::invalid_argument("boundary width size");
 auto hscore=[&](int a,int b){if(hydrogen.empty()||(conv[a]&&conv[b]))return 0.;
   const double xa=hydrogen[a],xb=hydrogen[b];
   return std::max(std::abs(xa-xb)/h_jump,std::abs(std::log10((xa+.02)/(xb+.02)))/.18*c.x_sensitivity);};
 constexpr double radial_floor=1e-9,conv_x_floor=1e-6;
 auto width=[&](int i){return q[i+1]-q[i];};
 auto thin=[&](int i){return i>0&&std::log1p((r[i+1]-r[i])/r[i])<radial_floor;};
 auto limit=[&](int a,int b){return std::min(c.max_dq,a==0?c.max_center_cell_dq:b==n-1?c.max_surface_cell_dq:c.max_dq);};
 auto score=[&](int a,int b,int k){double lo=g[k][a],hi=lo,t=tol[a];for(int i=a+1;i<=b;++i){lo=std::min(lo,g[k][i]);hi=std::max(hi,g[k][i]);t=std::min(t,tol[i]);}return (hi-lo)/t;};
 struct Group{int a,b;};std::vector<Group> groups;
 for(int a=0;a<n;){int b=a;
  if(a>0&&a<n-1){
   const int max_merge=thin(a)?8:2;
   while(b+1<n-1&&b-a+1<max_merge&&!keep[b]&&q[b+2]-q[a]<=limit(a,b+1)){
    bool fine=true;for(int k=0;k<int(g.size());++k)if(score(a,b+1,k)>.45)fine=false;
    const double merged=q[b+2]-q[a];
    bool balanced=merged<=c.mesh_max_allowed_ratio*width(a-1)&&merged<=c.mesh_max_allowed_ratio*width(b+2);
    if(hscore(a,b+1)>.6)fine=false;
    if(!h_power_fraction.empty()){
     double power=0.;for(int i=a;i<=b+1;++i)power+=h_power_fraction[i];
     if(power>c.h_power_fraction)fine=false;
     if(!h_cell_max_width.empty())for(int i=a;i<=b+1;++i)if(q[b+2]-q[a]>h_cell_max_width[i])fine=false;
    }
    if(!boundary_width.empty())for(int i=a;i<=b+1;++i)if(merged>.65*boundary_width[i])fine=false;
    if(!fine||(!balanced&&!thin(a)&&!thin(b+1)))break;
    ++b;
   }
  }
  groups.push_back({a,b});a=b+1;
 }
 std::vector<double> out{q.front()};int budget=std::max(0,c.max_allowed_nz-int(groups.size()));
 for(auto group:groups){int a=group.a,b=group.b;double w=q[b+1]-q[a];
  if(a==b&&budget>0){double local=0.;for(int j:{a-1,a+1})if(j>=0&&j<n){
    for(int k=0;k<int(g.size());++k){if(k==2&&conv[a]&&w<=2*conv_x_floor)continue;
     double dist=.5*(width(a)+width(j));local=std::max(local,std::abs(g[k][a]-g[k][j])*w/std::max(dist,1e-300)/std::min(tol[a],tol[j]));}
    local=std::max(local,hscore(a,j)*w/std::max(.5*(width(a)+width(j)),1e-300));
   }
   bool geom=a==0||std::log1p(.5*(r[a+1]-r[a])/r[a])>=2*radial_floor;
   const bool power_split=!h_power_fraction.empty()&&h_power_fraction[a]>c.h_power_fraction;
   const bool ahead_split=!h_cell_max_width.empty()&&w>h_cell_max_width[a];
   const bool boundary_split=!boundary_width.empty()&&w>boundary_width[a];
   if((power_split||ahead_split||boundary_split||local>1.||w>limit(a,b))&&geom&&w>=2*c.min_dq_for_split){
    const double parts=boundary_split?std::clamp(std::ceil(w/boundary_width[a]),2.,4.):2.;
    const int children=std::min({budget+1,int(parts),int(std::clamp(w/c.min_dq_for_split,2.,4.))});
    for(int k=1;k<children;++k){
     const double face=q[a]+w*double(k)/children;
     if(face>out.back()&&face<q[a+1]){out.push_back(face);--budget;}
    }
   }
  }
  out.push_back(q[b+1]);
 }
 return out;
}
}
