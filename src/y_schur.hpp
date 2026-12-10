#pragma once
#include "z_simd.hpp"
#include "banded.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>
#include <utility>

namespace star {
// Exact bordered-band elimination. No truncation, no independent evolution of
// the domains. Separator rows/columns are one whole zone at each partition.
// The local pivots cannot cross a separator; a rejected partition must use
// the original global pivoted band solver. All matrix coefficients are double.
class ParallelSchurFactor {
    struct Domain {
        int first=0,last=0,n=0,l=0,u=0,stride=0,nb=0,nc=0;
        std::vector<int> border_cols,border_rows,pivot,edge,bfirst,blast,cfirst,clast;
        std::vector<double> lu,border,below,update,rhs,interface_rhs,lower_factors;
        std::size_t row_offset(int k,int j)const {
            return std::size_t(k)*stride+(j-k+l);
        }
        double* row(int k,int j){return lu.data()+row_offset(k,j);}
        const double* row(int k,int j)const{return lu.data()+row_offset(k,j);}
        double* b(int k){return border.data()+std::size_t(k)*nb;}
        const double* b(int k)const{return border.data()+std::size_t(k)*nb;}
        double* c(int k){return below.data()+std::size_t(k)*nc;}
        const double* c(int k)const{return below.data()+std::size_t(k)*nc;}
        template<class Get,class Raw>
        void build(int start,int end,int lower,int upper,const std::vector<int>& separators,
                   const std::vector<int>& left,const std::vector<int>& right,const std::vector<double>& scale,Get&& a,Raw&& raw){
            first=start;last=end;n=end-start;l=lower;u=upper;stride=2*l+u+1;
            border_cols.clear();border_rows.clear();
            // Only the actual interface couplings, not all 24 variables per face.
            for(int s=0;s<int(separators.size());++s){
                const int j=separators[s];
                bool bc=false,br=false;
                for(int i=std::max(first,j-u);i<std::min(last,j+l+1);++i)bc|=a(i,j)!=0.;
                for(int i=std::max(first,j-l);i<std::min(last,j+u+1);++i)br|=a(j,i)!=0.;
                if(bc)border_cols.push_back(s);
                if(br)border_rows.push_back(s);
            }
            nb=int(border_cols.size());nc=int(border_rows.size());
            lu.assign(std::size_t(n)*stride,0.);border.assign(std::size_t(n)*nb,0.);
            below.assign(std::size_t(n)*nc,0.);update.assign(std::size_t(nc)*nb,0.);
            bfirst.assign(n,nb);blast.assign(n,0);cfirst.assign(n,nc);clast.assign(n,0);
            pivot.resize(n);edge.resize(n);rhs.resize(n);interface_rhs.resize(nc);
            lower_factors.resize(std::size_t(n)*l);
            for(int k=0;k<n;++k){
                const int i=first+k,j0=std::max(first,left[i]),j1=std::min(last-1,right[i]);
                if(j0<=j1){double* const dst=row(k,j0-first);const double* const src=raw(i,j0);
                    const double* const cs=scale.data()+j0;
                    for(int j=0;j<=j1-j0;++j)dst[j]=src[j]/cs[j];
                }
                edge[k]=std::max(k,j1-first);
            }
            // Only the few rows next to each separator can have an original
            // border coefficient. Interior rows start with zero border fill.
            for(int j=0;j<nb;++j){const int col=separators[border_cols[j]];
                for(int i=std::max(first,col-u);i<std::min(last,col+l+1);++i){const int k=i-first;const double v=a(i,col);
                    if(v!=0.){b(k)[j]=v;bfirst[k]=std::min(bfirst[k],j);blast[k]=std::max(blast[k],j+1);}
                }
            }
            for(int j=0;j<nc;++j){const int rowidx=separators[border_rows[j]];
                for(int i=std::max(first,rowidx-l);i<std::min(last,rowidx+u+1);++i){const int k=i-first;const double v=a(rowidx,i);
                    if(v!=0.){c(k)[j]=v;cfirst[k]=std::min(cfirst[k],j);clast[k]=std::max(clast[k],j+1);}
                }
            }
            for(int k=0;k<n;++k){
                const int hi=std::min(n-1,k+l);int p=k;
                for(int i=k+1;i<=hi;++i)if(std::abs(*row(i,k))>std::abs(*row(p,k)))p=i;
                const double diag=*row(p,k);
                if(!std::isfinite(diag)||std::abs(diag)<1e-14)throw std::runtime_error("Y local singular pivot");
                pivot[k]=p;
                double* const pr=row(k,k);
                if(p!=k){
                    const int endcol=std::max({k,edge[k],edge[p]});
                    std::swap_ranges(pr,pr+(endcol-k+1),row(p,k));
                    std::swap(edge[k],edge[p]);
                    if(nb)std::swap_ranges(b(k),b(k)+nb,b(p));
                    std::swap(bfirst[k],bfirst[p]);std::swap(blast[k],blast[p]);
                }
                const int right=std::max(k,edge[k]),tail=right-k;
                const int b0=bfirst[k],b1=blast[k];
                const bool ba=b0<b1;
                double* const lf=l?lower_factors.data()+std::size_t(k)*l:nullptr;
                for(int i=k+1;i<=hi;++i){
                    double* const dst=row(i,k);const double f=dst[0]/diag;lf[i-k-1]=f;dst[0]=f;
                    if(f==0.)continue;
                    zsimd::subtract_scaled(dst+1,pr+1,tail,f);
                    edge[i]=std::max(edge[i],right);
                    if(ba){double* const bi=b(i);const double* const bk=b(k);
                        zsimd::subtract_scaled(bi+b0,bk+b0,b1-b0,f);bfirst[i]=std::min(bfirst[i],b0);blast[i]=std::max(blast[i],b1);
                    }
                }
                // Eliminate the independent separator-row couplings. Store
                // multipliers by local column, so each update is contiguous.
                const int c0=cfirst[k],c1=clast[k];
                if(c0<c1){
                    double* const ck=c(k);bool active=false;
                    for(int r=c0;r<c1;++r){ck[r]/=diag;active|=ck[r]!=0.;}
                    if(active){
                        for(int j=1;j<=tail;++j){const double v=pr[j];if(v==0.)continue;double* const cj=c(k+j);
                            zsimd::subtract_scaled(cj+c0,ck+c0,c1-c0,v);
                            cfirst[k+j]=std::min(cfirst[k+j],c0);clast[k+j]=std::max(clast[k+j],c1);
                        }
                        if(ba)for(int r=c0;r<c1;++r){const double f=ck[r];if(f==0.)continue;
                            double* const sr=update.data()+std::size_t(r)*nb;const double* const bk=b(k);
                            zsimd::subtract_scaled(sr+b0,bk+b0,b1-b0,f);
                        }
                    }
                }
            }
            for(double v:update)if(!std::isfinite(v))throw std::runtime_error("Y nonfinite Schur update");
        }
        void forward(const std::vector<double>& global){
            std::copy(global.begin()+first,global.begin()+last,rhs.begin());
            std::fill(interface_rhs.begin(),interface_rhs.end(),0.);
            for(int k=0;k<n;++k){
                if(pivot[k]!=k)std::swap(rhs[k],rhs[pivot[k]]);
                const double v=rhs[k];
                const int count=std::min(n-1-k,l);
                if(count){const double* const lf=lower_factors.data()+std::size_t(k)*l;double* const dst=rhs.data()+k+1;
                    for(int i=0;i<count;++i)dst[i]-=lf[i]*v;
                }
                if(cfirst[k]<clast[k]){const double* const ck=c(k);for(int r=cfirst[k];r<clast[k];++r)interface_rhs[r]-=ck[r]*v;}
            }
        }
        void backward(const std::vector<double>& s,std::vector<double>& result)const{
            double* const x=result.data()+first;
            for(int k=n-1;k>=0;--k){
                double v=rhs[k];const double* const pr=row(k,k);
                if(bfirst[k]<blast[k]){const double* const bk=b(k);for(int j=bfirst[k];j<blast[k];++j)v-=bk[j]*s[border_cols[j]];}
                for(int j=k+1;j<=edge[k];++j)v-=pr[j-k]*x[j];
                x[k]=v/pr[0];
                if(!std::isfinite(x[k]))throw std::runtime_error("Y nonfinite local solution");
            }
        }
    };
    int n_=0,l_=0,u_=0,width_=0,zone_=0,tiles_=0;
    std::vector<Domain> domains_;
    std::vector<int> separators_,left_,right_,partial_first_;
    std::vector<std::vector<double>> partial_cols_;
    std::vector<double> raw_,rows_,cols_,schur_,srhs_,scaled_rhs_,solution_,errors_;
    struct InterfaceEntry {int row,col;double v;};
    std::vector<std::vector<InterfaceEntry>> interface_entries_;
    CompactBandFactor interface_;
    double& at(int i,int j){return raw_[std::size_t(i)*width_+j-i+l_];}
    const double* raw_row(int i,int j)const{return raw_.data()+(std::size_t(i)*width_+(j-i+l_));}
    double get(int i,int j)const{return j<left_[i]||j>right_[i]?0.:*raw_row(i,j)/cols_[j];}
    // A zone separator only touches its immediate neighbors after local
    // elimination. Keep its original block-band instead of dense storage.
    double& s(int i,int j){
        if(std::abs(i/zone_-j/zone_)>1)throw std::runtime_error("Y separator is not block tridiagonal");
        return schur_[std::size_t(i)*(3*zone_)+j-(i/zone_-1)*zone_];
    }
public:
    template<class Entry,class Dispatch>
    void factor(const std::vector<std::vector<Entry>>& entries,int zone_width,int lower,int upper,int parts,Dispatch&& dispatch){
        zone_=zone_width;l_=lower;u_=upper;width_=lower+upper+1;
        const int nz=int(entries.size());n_=nz*zone_;
        if(parts<2||nz<parts*3||zone_<=0)throw std::invalid_argument("Y invalid domain partition");
        tiles_=std::min(nz,parts*4);raw_.resize(std::size_t(n_)*width_);rows_.resize(n_);cols_.resize(n_);
        left_.resize(n_);right_.resize(n_);partial_cols_.resize(tiles_);partial_first_.resize(tiles_);
        scaled_rhs_.resize(n_);solution_.resize(n_);errors_.resize(tiles_);
        // Row-zone tiles own complete rows. Flux entries may belong to the
        // face owner rather than the column owner. Combine assembly, row
        // equilibration and contiguous thread-local column maxima in one pass.
        dispatch(tiles_,[&](int t){const int lo=nz*t/tiles_,hi=nz*(t+1)/tiles_;
            const int a=lo*zone_,b=hi*zone_,first=std::max(0,a-l_),last=std::min(n_,b+u_);
            auto& partial=partial_cols_[t];partial_first_[t]=first;partial.assign(last-first,0.);
            std::fill(raw_.begin()+std::size_t(a)*width_,raw_.begin()+std::size_t(b)*width_,0.);
            for(int i=a;i<b;++i)left_[i]=right_[i]=i;
            for(int g=std::max(0,lo-1);g<std::min(nz,hi+1);++g)for(const auto& e:entries[g]){
                if(e.row<0||e.row>=n_||e.col<0||e.col>=n_||std::abs(e.row/zone_-g)>1||std::abs(e.col/zone_-g)>1||std::abs(e.row/zone_-e.col/zone_)>1||e.col<e.row-l_||e.col>e.row+u_||!std::isfinite(e.v))
                    throw std::runtime_error("Y invalid grouped band entry");
                if(e.row>=a&&e.row<b&&e.v!=0.){at(e.row,e.col)+=e.v;left_[e.row]=std::min(left_[e.row],e.col);right_[e.row]=std::max(right_[e.row],e.col);}
            }
            for(int i=a;i<b;++i){const int j0=left_[i],j1=right_[i];double scale=0.;double* const r=&at(i,j0);
                for(int k=0;k<=j1-j0;++k){const double v=r[k];if(!std::isfinite(v))throw std::runtime_error("Y invalid matrix");scale=std::max(scale,std::abs(v));}
                if(!(scale>0.))throw std::runtime_error("Y empty row");rows_[i]=scale;
                double* const pc=partial.data()+(j0-first);
                for(int k=0;k<=j1-j0;++k){r[k]/=scale;pc[k]=std::max(pc[k],std::abs(r[k]));}
            }
        });
        dispatch(tiles_,[&](int t){const int a=n_*t/tiles_,b=n_*(t+1)/tiles_;
            std::fill(cols_.begin()+a,cols_.begin()+b,0.);
            for(int k=0;k<tiles_;++k){const int first=partial_first_[k],lo=std::max(a,first),hi=std::min(b,first+int(partial_cols_[k].size()));
                for(int j=lo;j<hi;++j)cols_[j]=std::max(cols_[j],partial_cols_[k][j-first]);
            }
            for(int j=a;j<b;++j)if(!(cols_[j]>0.)||!std::isfinite(cols_[j]))throw std::runtime_error("Y empty column");
        });
        // Divide by the column scale while copying to the local factors, not
        // in another full-band memory pass. Raw retains only row scaling.
        domains_.resize(parts);separators_.clear();
        for(int d=1;d<parts;++d){const int cut=nz*d/parts*zone_;for(int k=0;k<zone_;++k)separators_.push_back(cut+k);}
        const int ns=int(separators_.size());schur_.assign(std::size_t(ns)*3*zone_,0.);srhs_.resize(ns);
        for(int i=0;i<ns;++i)
            for(int j=std::max(0,(i/zone_-1)*zone_);j<std::min(ns,(i/zone_+2)*zone_);++j)
                s(i,j)=get(separators_[i],separators_[j]);
        dispatch(parts,[&](int d){
            const int a=d==0?0:separators_[(d-1)*zone_]+zone_,b=d==parts-1?n_:separators_[d*zone_];
            domains_[d].build(a,b,l_,u_,separators_,left_,right_,cols_,[&](int i,int j){return get(i,j);},[&](int i,int j){return raw_row(i,j);});
        });
        // Independent domain contributions summed in fixed mass-coordinate order.
        for(const auto& d:domains_)for(int i=0;i<d.nc;++i)for(int j=0;j<d.nb;++j)s(d.border_rows[i],d.border_cols[j])+=d.update[std::size_t(i)*d.nb+j];
        const int groups=ns/zone_;
        interface_entries_.resize(groups);
        dispatch(groups,[&](int g){
            auto& entries=interface_entries_[g];entries.clear();
            for(int i=g*zone_;i<(g+1)*zone_;++i)
                for(int j=std::max(0,(g-1)*zone_);j<std::min(ns,(g+2)*zone_);++j)
                    if(s(i,j)!=0.)entries.push_back({i,j,s(i,j)});
        });
        if(!interface_.factor_grouped(interface_entries_,zone_,groups,true,dispatch))
            interface_.factor(interface_entries_,ns,true);
    }
    template<class Dispatch>
    std::vector<double> solve(const std::vector<double>& rhs,Dispatch&& dispatch){
        if(int(rhs.size())!=n_)throw std::invalid_argument("Y wrong RHS size");
        for(int i=0;i<n_;++i)scaled_rhs_[i]=rhs[i]/rows_[i];
        dispatch(int(domains_.size()),[&](int d){domains_[d].forward(scaled_rhs_);});
        const int ns=int(separators_.size());
        for(int i=0;i<ns;++i)srhs_[i]=scaled_rhs_[separators_[i]];
        for(const auto& d:domains_)for(int i=0;i<d.nc;++i)srhs_[d.border_rows[i]]+=d.interface_rhs[i];
        srhs_=interface_.solve(srhs_);
        for(int i=0;i<ns;++i)solution_[separators_[i]]=srhs_[i];
        dispatch(int(domains_.size()),[&](int d){domains_[d].backward(srhs_,solution_);});
        // New mathematical factorization needs a cheap backward-error guard.
        // It checks the original equilibrated linear system, not new physics
        // or a changed nonlinear convergence criterion. No iterative refinement.
        std::vector<double> result(n_);for(int i=0;i<n_;++i){result[i]=solution_[i]/cols_[i];if(!std::isfinite(result[i]))throw std::runtime_error("Y nonfinite unscaled solution");}
        dispatch(tiles_,[&](int t){double worst=0.;for(int i=n_*t/tiles_;i<n_*(t+1)/tiles_;++i){
            double residual=-scaled_rhs_[i],scale=std::abs(scaled_rhs_[i]);
            const int j0=left_[i],j1=right_[i];const double* const r=raw_row(i,j0);
            for(int j=j0;j<=j1;++j){double v=r[j-j0]*result[j];residual+=v;scale+=std::abs(v);}
            if(!std::isfinite(residual)||!std::isfinite(scale))throw std::runtime_error("Y nonfinite linear defect");
            if(scale>0.)worst=std::max(worst,std::abs(residual)/scale);
        }errors_[t]=worst;});
        if(*std::max_element(errors_.begin(),errors_.end())>1e-10)throw std::runtime_error("Y linear backward error");
        return result;
    }
};
} // namespace star
