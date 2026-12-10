#pragma once
#include "z_simd.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
namespace star {
// Equilibrated band LU with partial pivoting across the full lower bandwidth.
// Row maps retain the upper-band fill introduced by pivoting. Row and column
// equilibration reduce the large scale disparity between r, L, T and rho rows.
using SparseRow=std::map<int,double>;
inline std::vector<double> solve_band(std::vector<SparseRow> a,std::vector<double> b,int lower,double* min_pivot=nullptr){
    const int n=int(a.size());
    if(int(b.size())!=n || lower<0)throw std::invalid_argument("invalid band system dimensions");
    for(int i=0;i<n;i++){
        double scale=0;
        for(const auto& e:a[i]){
            if(e.first<0||e.first>=n)throw std::runtime_error("structure Jacobian column outside matrix");
            if(!std::isfinite(e.second))throw std::runtime_error("structure Jacobian nonfinite row "+std::to_string(i));
            scale=std::max(scale,std::abs(e.second));
        }
        if(!(scale>0)||!std::isfinite(b[i]))throw std::runtime_error("structure Jacobian empty/nonfinite row "+std::to_string(i));
        for(auto& e:a[i])e.second/=scale;
        b[i]/=scale;
    }
    // A x=b, B=A diag(1/c) and y=diag(c)x. Solve B y=b, then recover x.
    std::vector<double> column_scale(n,0.);
    for(const auto& row:a)for(const auto& e:row)
        column_scale[e.first]=std::max(column_scale[e.first],std::abs(e.second));
    for(int j=0;j<n;j++)if(!(column_scale[j]>0)||!std::isfinite(column_scale[j]))
        throw std::runtime_error("structure Jacobian empty/nonfinite column "+std::to_string(j));
    for(auto& row:a)for(auto& e:row)e.second/=column_scale[e.first];
    auto at=[&](int i,int j){auto it=a[i].find(j);return it==a[i].end()?0.:it->second;};
    if(min_pivot)*min_pivot=std::numeric_limits<double>::infinity();
    for(int k=0;k<n;k++){
        int p=k,hi=std::min(n-1,k+lower);
        for(int i=k+1;i<=hi;i++)if(std::abs(at(i,k))>std::abs(at(p,k)))p=i;
        if(!std::isfinite(at(p,k))||std::abs(at(p,k))<1e-14)
            throw std::runtime_error("structure band LU singular pivot row "+std::to_string(k)+" (zone "+std::to_string(k/4)+", equation "+std::to_string(k%4)+")");
        if(p!=k){std::swap(a[p],a[k]);std::swap(b[p],b[k]);}
        double pivot=at(k,k);
        if(min_pivot)*min_pivot=std::min(*min_pivot,std::abs(pivot));
        for(int i=k+1;i<=hi;i++){
            double f=at(i,k)/pivot;a[i].erase(k);if(f==0)continue;
            for(auto it=a[k].upper_bound(k);it!=a[k].end();++it)a[i][it->first]-=f*it->second;
            b[i]-=f*b[k];
        }
    }
    std::vector<double> x(n);
    for(int i=n-1;i>=0;i--){
        double sum=b[i];for(auto it=a[i].upper_bound(i);it!=a[i].end();++it)sum-=it->second*x[it->first];
        x[i]=sum/at(i,i);if(!std::isfinite(x[i]))throw std::runtime_error("structure band LU nonfinite correction");
    }
    for(int i=0;i<n;i++){
        x[i]/=column_scale[i];
        if(!std::isfinite(x[i]))throw std::runtime_error("structure band LU nonfinite unscaled correction");
    }
    return x;
}
// Compact general-band LU, with the same equilibration and partial pivoting
// as solve_band. Each physical row reserves the original lower band and
// upper+lower columns of fill. Row swaps operate only on the active tail.
inline std::vector<double> solve_compact_band(std::vector<SparseRow> sparse,std::vector<double> b){
    const int n=int(sparse.size());
    if(n==0||int(b.size())!=n)throw std::invalid_argument("invalid compact band system");
    int lower=0,upper=0;
    for(int i=0;i<n;i++)for(auto e:sparse[i]){
        if(e.first<0||e.first>=n||!std::isfinite(e.second))throw std::runtime_error("invalid compact band entry");
        if(e.second!=0){lower=std::max(lower,i-e.first);upper=std::max(upper,e.first-i);}
    }
    const int width=2*lower+upper+1, fill=upper+lower;
    std::vector<double> matrix(static_cast<size_t>(n)*width,0.), column(n,0.);
    auto a=[&](int i,int j)->double& {return matrix[static_cast<size_t>(i)*width+j-i+lower];};
    for(int i=0;i<n;i++){
        double scale=0.;for(auto e:sparse[i])scale=std::max(scale,std::abs(e.second));
        if(!(scale>0)||!std::isfinite(b[i]))throw std::runtime_error("empty/nonfinite compact band row");
        b[i]/=scale;
        for(auto e:sparse[i])if(e.second!=0.){double v=e.second/scale;a(i,e.first)=v;column[e.first]=std::max(column[e.first],std::abs(v));}
    }
    sparse.clear();sparse.shrink_to_fit();
    for(double v:column)if(!(v>0)||!std::isfinite(v))throw std::runtime_error("empty compact band column");
    for(int i=0;i<n;i++)for(int j=std::max(0,i-lower);j<=std::min(n-1,i+upper);j++)a(i,j)/=column[j];
    for(int k=0;k<n;k++){
        const int hi=std::min(n-1,k+lower),right=std::min(n-1,k+fill);
        int pivot=k;
        for(int i=k+1;i<=hi;i++)if(std::abs(a(i,k))>std::abs(a(pivot,k)))pivot=i;
        if(!std::isfinite(a(pivot,k))||std::abs(a(pivot,k))<1e-14)throw std::runtime_error("coupled band LU singular pivot row "+std::to_string(k));
        if(pivot!=k){for(int j=k;j<=right;j++)std::swap(a(k,j),a(pivot,j));std::swap(b[k],b[pivot]);}
        const double diag=a(k,k);
        for(int i=k+1;i<=hi;i++){
            const double f=a(i,k)/diag;a(i,k)=0.;if(f==0.)continue;
            for(int j=k+1;j<=right;j++)a(i,j)-=f*a(k,j);
            b[i]-=f*b[k];
        }
    }
    std::vector<double> x(n);
    for(int i=n-1;i>=0;i--){
        double sum=b[i];for(int j=i+1;j<=std::min(n-1,i+fill);j++)sum-=a(i,j)*x[j];
        x[i]=sum/a(i,i);if(!std::isfinite(x[i]))throw std::runtime_error("nonfinite compact band solution");
    }
    for(int i=0;i<n;i++){x[i]/=column[i];if(!std::isfinite(x[i]))throw std::runtime_error("nonfinite unscaled compact band solution");}
    return x;
}


// The coupled solver can use one factorization for multiple Newton residuals.
class CompactBandFactor {
    int n=0, lower=0, width=0, fill=0;
    std::vector<double> matrix, column, row_scale, forward_multipliers;
    std::vector<int> pivots,right_edge,left_edge;
    bool trim_tail=false;
    double pivot_floor=1e-14;
    double& a(int i,int j){return matrix[static_cast<std::size_t>(i)*width+j-i+lower];}
    double a(int i,int j)const{return matrix[static_cast<std::size_t>(i)*width+j-i+lower];}
    void eliminate(){
        forward_multipliers.resize(static_cast<std::size_t>(n)*lower);
        for(int k=0;k<n;k++){
            const int hi=std::min(n-1,k+lower),right=std::min(n-1,k+fill);
            int pivot=k;
            for(int i=k+1;i<=hi;i++)if(std::abs(a(i,k))>std::abs(a(pivot,k)))pivot=i;
            if(!std::isfinite(a(pivot,k))||std::abs(a(pivot,k))<pivot_floor)throw std::runtime_error("coupled band LU singular pivot row "+std::to_string(k));
            pivots[k]=pivot;
            double* const pivot_row=&a(k,k);
            if(pivot!=k){
                const int swap_end=trim_tail?std::max({k,right_edge[k],right_edge[pivot]}):right;
                std::swap_ranges(pivot_row,pivot_row+(swap_end-k+1),&a(pivot,k));
                if(trim_tail)std::swap(right_edge[k],right_edge[pivot]);
            }
            const int active_right=trim_tail?std::max(k,right_edge[k]):right;
            const int tail=active_right-k;
            const double diag=pivot_row[0];
            for(int i=k+1;i<=hi;i++){
                double* const dst=&a(i,k);
                const double f=dst[0]/diag;
                forward_multipliers[static_cast<std::size_t>(k)*lower+i-k-1]=f;
                dst[0]=f;
                if(f==0.)continue;
                // Contiguous independent columns, same scalar arithmetic order.
                zsimd::subtract_scaled(dst+1,pivot_row+1,tail,f);
                if(trim_tail)right_edge[i]=std::max(right_edge[i],active_right);
            }
        }
    }
public:
    template<class Entry>
    void factor(const std::vector<std::vector<Entry>>& entries,int dimension,bool sparse_tail=false,double pivot_floor_override=1e-14){
        if(!(pivot_floor_override>=1e-29&&pivot_floor_override<=1e-14))throw std::invalid_argument("invalid compact band pivot floor");
        pivot_floor=pivot_floor_override;trim_tail=sparse_tail;
        n=dimension;

        if(n<=0)
            throw std::invalid_argument("Empty band system");

        lower=0;
        int upper=0;

        for(const auto& group:entries)
            for(const auto& e:group){
                if(e.row<0 || e.row>=n ||
                   e.col<0 || e.col>=n ||
                   !std::isfinite(e.v))
                    throw std::runtime_error(
                        "Invalid Jacobian entry");

                if(e.v!=0.){
                    lower=std::max(lower,e.row-e.col);
                    upper=std::max(upper,e.col-e.row);
                }
            }

        width=2*lower+upper+1;
        fill=upper+lower;
        matrix.assign(static_cast<std::size_t>(n)*width,0.);
        column.assign(n,0.);
        row_scale.resize(n);
        pivots.resize(n);
        if(trim_tail)right_edge.resize(n);

        // Same accumulation order as the original row maps.
        for(const auto& group:entries)
            for(const auto& e:group)
                if(e.v!=0.)
                    a(e.row,e.col)+=e.v;

        for(int i=0;i<n;i++){
            const int left=std::max(0,i-lower);
            const int right=std::min(n-1,i+upper);

            double scale=0.;int last=i;

            for(int j=left;j<=right;j++){
                if(!std::isfinite(a(i,j)))
                    throw std::runtime_error(
                        "Nonfinite matrix");

                scale=std::max(scale,std::abs(a(i,j)));
                if(trim_tail&&a(i,j)!=0.)last=std::max(last,j);
            }

            if(!(scale>0.))
                throw std::runtime_error(
                    "Empty/nonfinite band row");

            row_scale[i]=scale;
            if(trim_tail)right_edge[i]=last;

            for(int j=left;j<=right;j++){
                a(i,j)/=scale;

                column[j]=std::max(
                    column[j],std::abs(a(i,j)));
            }
        }
        for(double v:column)if(!(v>0)||!std::isfinite(v))throw std::runtime_error("empty compact band column");
        for(int i=0;i<n;i++)for(int j=std::max(0,i-lower);j<=std::min(n-1,i+upper);j++)a(i,j)/=column[j];
        eliminate();
    }

    // E: grouped row ownership. Entries may be emitted by a neighboring
    // column/face owner. Accumulate each row in the same group/entry order
    // as factor(), then use exactly the same pivot and elimination routine.
    template<class Entry,class Dispatch>
    bool factor_grouped(const std::vector<std::vector<Entry>>& entries,int zone_width,int tiles,bool sparse_tail,Dispatch&& dispatch){
        const int nz=int(entries.size());
        if(zone_width<=0||nz<2||tiles<2)return false;
        tiles=std::min(tiles,nz);n=nz*zone_width;trim_tail=sparse_tail;pivot_floor=1e-14;
        std::vector<std::array<int,3>> extents(tiles);
        dispatch(tiles,[&](int t){
            auto& ex=extents[t];ex={0,0,1};
            for(int g=nz*t/tiles;g<nz*(t+1)/tiles;++g)for(const auto& e:entries[g]){
                if(e.row<0||e.row>=n||e.col<0||e.col>=n||!std::isfinite(e.v))throw std::runtime_error("Invalid Jacobian entry");
                if(std::abs(e.row/zone_width-g)>1)ex[2]=0;
                if(e.v!=0.){ex[0]=std::max(ex[0],e.row-e.col);ex[1]=std::max(ex[1],e.col-e.row);}
            }
        });
        lower=0;int upper=0;
        for(auto e:extents){if(!e[2])return false;lower=std::max(lower,e[0]);upper=std::max(upper,e[1]);}
        width=2*lower+upper+1;fill=upper+lower;
        matrix.resize(std::size_t(n)*width);column.resize(n);row_scale.resize(n);pivots.resize(n);
        if(trim_tail){right_edge.resize(n);left_edge.resize(n);}
        std::vector<std::vector<double>> partial(tiles);std::vector<int> first(tiles);
        dispatch(tiles,[&](int t){
            const int lo=nz*t/tiles,hi=nz*(t+1)/tiles,begin=lo*zone_width,end=hi*zone_width;
            std::fill(matrix.begin()+std::size_t(begin)*width,matrix.begin()+std::size_t(end)*width,0.);
            if(trim_tail)for(int i=begin;i<end;++i)left_edge[i]=right_edge[i]=i;
            for(int g=std::max(0,lo-1);g<std::min(nz,hi+1);++g)for(const auto& e:entries[g])
                if(e.row>=begin&&e.row<end&&e.v!=0.){
                    a(e.row,e.col)+=e.v;
                    if(trim_tail){
                        left_edge[e.row]=std::min(left_edge[e.row],e.col);
                        right_edge[e.row]=std::max(right_edge[e.row],e.col);
                    }
                }
            first[t]=std::max(0,begin-lower);auto& pc=partial[t];pc.assign(std::min(n,end+upper)-first[t],0.);
            for(int i=begin;i<end;++i){
                const int l=trim_tail?left_edge[i]:std::max(0,i-lower),r=trim_tail?right_edge[i]:std::min(n-1,i+upper);double scale=0.;int last=i;
                for(int j=l;j<=r;++j){const double v=a(i,j);if(!std::isfinite(v))throw std::runtime_error("Nonfinite matrix");scale=std::max(scale,std::abs(v));if(trim_tail&&v!=0.)last=std::max(last,j);}
                if(!(scale>0.))throw std::runtime_error("Empty/nonfinite band row");
                row_scale[i]=scale;if(trim_tail)right_edge[i]=last;
                for(int j=l;j<=r;++j){a(i,j)/=scale;pc[j-first[t]]=std::max(pc[j-first[t]],std::abs(a(i,j)));}
            }
        });
        dispatch(tiles,[&](int t){
            const int begin=n*t/tiles,end=n*(t+1)/tiles;
            std::fill(column.begin()+begin,column.begin()+end,0.);
            for(int k=0;k<tiles;++k){const int l=std::max(begin,first[k]),r=std::min(end,first[k]+int(partial[k].size()));
                for(int j=l;j<r;++j)column[j]=std::max(column[j],partial[k][j-first[k]]);}
            for(int j=begin;j<end;++j)if(!(column[j]>0.)||!std::isfinite(column[j]))throw std::runtime_error("empty compact band column");
        });
        dispatch(tiles,[&](int t){for(int i=n*t/tiles;i<n*(t+1)/tiles;++i)
            for(int j=trim_tail?left_edge[i]:std::max(0,i-lower);
                j<=(trim_tail?right_edge[i]:std::min(n-1,i+upper));++j)a(i,j)/=column[j];});
        eliminate();return true;
    }

    std::vector<double> solve(std::vector<double> b) const {
        if(static_cast<int>(b.size())!=n)throw std::invalid_argument("Incorrect band RHS size");
        for(int i=0;i<n;i++)b[i]/=row_scale[i];
        // Each pivot swaps the active tail only. Replay row swaps in elimination order.
        for(int k=0;k<n;k++){
            if(pivots[k]!=k)std::swap(b[k],b[pivots[k]]);
            const int length=std::min(n-1-k,lower);
            if(length)zsimd::subtract_scaled(b.data()+k+1,
                forward_multipliers.data()+static_cast<std::size_t>(k)*lower,length,b[k]);
        }
        std::vector<double> x(n);
        for(int i=n-1;i>=0;i--){
            double sum=b[i];for(int j=i+1;j<=(trim_tail?right_edge[i]:std::min(n-1,i+fill));j++)sum-=a(i,j)*x[j];
            x[i]=sum/a(i,i);if(!std::isfinite(x[i]))throw std::runtime_error("nonfinite compact band solution");
        }
        for(int i=0;i<n;i++){x[i]/=column[i];if(!std::isfinite(x[i]))throw std::runtime_error("nonfinite unscaled compact band solution");}
        return x;
    }
};

// Stage10W: column-zone-owned direct assembly. No triplets or serial scatter.
// The physical stride reserves the known structural envelope; the numerical
// bandwidth is still derived from nonzero entries, as in CompactBandFactor.
class DirectBandFactor {
    int n=0, lo_cap=0, up_cap=0, stride=0, lower=0, upper=0;
    std::vector<double> matrix,column,row_scale;
    std::vector<int> pivots,right_edge,left_edge;
    std::vector<std::array<int,2>> extents;
    double& a(int i,int j){return matrix[std::size_t(i)*stride+j-i+lo_cap];}
    double a(int i,int j)const{return matrix[std::size_t(i)*stride+j-i+lo_cap];}
public:
    template<class Dispatch>
    void begin(int dimension,int l,int u,int groups,Dispatch&& dispatch){
        n=dimension;lo_cap=l;up_cap=u;stride=2*l+u+1;
        if(n<=0||l<0||u<0||groups<=0)throw std::invalid_argument("invalid direct band dimensions");
        matrix.resize(std::size_t(n)*stride);
        extents.resize(groups);column.resize(n);row_scale.resize(n);pivots.resize(n);right_edge.resize(n);
        dispatch(groups,[&](int g){
            const auto first=std::size_t(n)*g/groups,last=std::size_t(n)*(g+1)/groups;
            std::fill(matrix.begin()+first*stride,matrix.begin()+last*stride,0.);
            extents[g]={0,0};
        });
    }
    // All writes to a given (row,col) must belong to a single group. Within
    // that group the old accumulation order is preserved, including duplicates.
    void put(int group,int row,int col,double value){
        if(value==0.)return;
        if(row<0||row>=n||col<0||col>=n||row-col>lo_cap||col-row>up_cap||!std::isfinite(value))
            throw std::runtime_error("invalid direct Jacobian entry");
        auto& e=extents[group]; e[0]=std::max(e[0],row-col);e[1]=std::max(e[1],col-row);
        a(row,col)+=value;
    }
    template<class Dispatch>
    void equilibrate(int groups,Dispatch&& dispatch){
        lower=upper=0;
        for(auto e:extents){lower=std::max(lower,e[0]);upper=std::max(upper,e[1]);}
        auto bounds=[&](int g){return std::array<int,2>{int(std::size_t(n)*g/groups),int(std::size_t(n)*(g+1)/groups)};};
        // Row and column maxima are independent. Keep the same two divisions
        // as D2 (no reciprocal multiplication, no altered summation).
        dispatch(groups,[&](int g){auto b=bounds(g);for(int i=b[0];i<b[1];++i){
            const int left=std::max(0,i-lower),right=std::min(n-1,i+upper);
            double scale=0.;int last=i;
            for(int j=left;j<=right;++j){const double v=a(i,j);
                if(!std::isfinite(v))throw std::runtime_error("Nonfinite matrix");
                scale=std::max(scale,std::abs(v));if(v!=0.)last=std::max(last,j);
            }
            if(!(scale>0.))throw std::runtime_error("Empty/nonfinite band row");
            row_scale[i]=scale;right_edge[i]=last;
            for(int j=left;j<=right;++j)a(i,j)/=scale;
        }});
        dispatch(groups,[&](int g){auto b=bounds(g);for(int j=b[0];j<b[1];++j){
            double scale=0.;for(int i=std::max(0,j-upper);i<=std::min(n-1,j+lower);++i)scale=std::max(scale,std::abs(a(i,j)));
            if(!(scale>0.)||!std::isfinite(scale))throw std::runtime_error("empty compact band column");
            column[j]=scale;
        }});
        dispatch(groups,[&](int g){auto b=bounds(g);for(int i=b[0];i<b[1];++i)
            for(int j=std::max(0,i-lower);j<=right_edge[i];++j)a(i,j)/=column[j];
        });
    }
    void factor_lu(){
        // Track each row's conservative rightmost possible nonzero, including
        // pivot fill. Avoid streaming the zero-only tail of the global band.
        // Pivot order and arithmetic of every potentially nonzero update stay unchanged.
        for(int k=0;k<n;++k){
            const int hi=std::min(n-1,k+lower);
            int pivot=k;for(int i=k+1;i<=hi;++i)if(std::abs(a(i,k))>std::abs(a(pivot,k)))pivot=i;
            if(!std::isfinite(a(pivot,k))||std::abs(a(pivot,k))<1e-14)throw std::runtime_error("coupled band LU singular pivot row "+std::to_string(k));
            pivots[k]=pivot;
            double* const pr=&a(k,k);
            if(pivot!=k){
                const int end=std::max({k,right_edge[k],right_edge[pivot]});
                std::swap_ranges(pr,pr+(end-k+1),&a(pivot,k));
                std::swap(right_edge[k],right_edge[pivot]);
            }
            const int right=std::max(k,right_edge[k]),tail=right-k;
            const double diag=pr[0];
            for(int i=k+1;i<=hi;++i){
                double* const dst=&a(i,k);const double f=dst[0]/diag;dst[0]=f;if(f==0.)continue;
                zsimd::subtract_scaled(dst+1,pr+1,tail,f);
                right_edge[i]=std::max(right_edge[i],right);
            }
        }
    }
    std::vector<double> solve(std::vector<double> b)const{
        if(int(b.size())!=n)throw std::invalid_argument("Incorrect band RHS size");
        for(int i=0;i<n;++i)b[i]/=row_scale[i];
        for(int k=0;k<n;++k){if(pivots[k]!=k)std::swap(b[k],b[pivots[k]]);
            for(int i=k+1;i<=std::min(n-1,k+lower);++i)b[i]-=a(i,k)*b[k];}
        std::vector<double>x(n);
        for(int i=n-1;i>=0;--i){double sum=b[i];for(int j=i+1;j<=right_edge[i];++j)sum-=a(i,j)*x[j];
            x[i]=sum/a(i,i);if(!std::isfinite(x[i]))throw std::runtime_error("nonfinite compact band solution");}
        for(int i=0;i<n;++i){x[i]/=column[i];if(!std::isfinite(x[i]))throw std::runtime_error("nonfinite unscaled compact band solution");}
        return x;
    }
};

}
