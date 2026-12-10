#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
namespace star::beta1 {
// Portable unevaluated sum of two binary64 numbers; no long-double ABI assumption.
// Requires ordinary IEEE arithmetic (no reassociation/fast-math).
struct DD {
    double hi=0.,lo=0.;
    DD()=default; DD(double v):hi(v){} DD(double h,double l):hi(h),lo(l){}
    static DD sum(double a,double b){double s=a+b,v=s-a;return {s,(a-(s-v))+(b-v)};}
    static DD product(double a,double b){double p=a*b;return {p,std::fma(a,b,-p)};}
    double value()const{return hi+lo;}
    friend DD operator+(DD a,DD b){auto s=sum(a.hi,b.hi);return sum(s.hi,s.lo+a.lo+b.lo);}
    friend DD operator-(DD a,DD b){return a+DD(-b.hi,-b.lo);}
    friend DD operator*(DD a,DD b){auto p=product(a.hi,b.hi);return sum(p.hi,p.lo+a.hi*b.lo+a.lo*b.hi);}
    friend DD operator/(DD a,DD b){double q=a.hi/b.hi;auto r=a-b*DD(q);return DD(q)+DD(r.hi/b.hi);}
    DD& operator+=(DD b){return *this=*this+b;} DD& operator-=(DD b){return *this=*this-b;}
};
// Componentwise backward error against the original, unscaled system.
// Compute the residual in double-double, not from the LU factors.
struct LinearAudit {std::vector<double> residual;double error=0.,raw_error=0.,max_absolute=0.;int worst_row=-1;};
template<class Groups> LinearAudit audit(const Groups& entries,const std::vector<double>& b,const std::vector<double>& x){
    if(b.size()!=x.size())throw std::invalid_argument("Beta1 linear audit dimensions");
    std::vector<DD> r(b.begin(),b.end());std::vector<double> denom(b.size());
    for(size_t i=0;i<b.size();++i)denom[i]=std::abs(b[i]);
    for(const auto& group:entries)for(const auto& e:group){r[e.row]-=DD::product(e.v,x[e.col]);denom[e.row]+=std::abs(e.v*x[e.col]);}
    LinearAudit out;out.residual.resize(b.size());
    for(size_t i=0;i<b.size();++i){out.residual[i]=r[i].value();double raw=denom[i]>0?std::abs(out.residual[i])/denom[i]:std::abs(out.residual[i]);
        // Near-zero rows have no meaningful relative accuracy. The additive
        // floor is 1e-14 in normalized nonlinear residual units (5e-12*0.002).
        double error=std::abs(out.residual[i])/(denom[i]+0.002);if(!std::isfinite(error)||!std::isfinite(denom[i])||!std::isfinite(out.residual[i]))throw std::runtime_error("Beta1 nonfinite linear audit");out.raw_error=std::max(out.raw_error,raw);out.max_absolute=std::max(out.max_absolute,std::abs(out.residual[i]));if(error>out.error){out.error=error;out.worst_row=int(i);}}
    return out;
}
// Each ownership tile accumulates the same entries in the same order as
// audit(). Grouped Jacobian assembly only emits into neighboring zones.
template<class Groups,class Dispatch>
void audit_grouped(const Groups& entries,const std::vector<double>& b,const std::vector<double>& x,
                   int width,int tiles,Dispatch&& dispatch,LinearAudit& out,
                   std::vector<DD>& residual,std::vector<double>& denom,std::vector<LinearAudit>& stats){
    const int zones=int(entries.size());
    residual.resize(b.size());denom.resize(b.size());out.residual.resize(b.size());stats.resize(tiles);
    dispatch(tiles,[&](int tile){
        const int lo=zones*tile/tiles,hi=zones*(tile+1)/tiles;
        const int first=lo*width,last=hi*width;
        auto& local=stats[tile];
        local.error=local.raw_error=local.max_absolute=0.;local.worst_row=-1;
        for(int i=first;i<last;++i){residual[i]=DD(b[i]);denom[i]=std::abs(b[i]);}
        for(int g=std::max(0,lo-1);g<std::min(zones,hi+1);++g)
            for(const auto& e:entries[g])if(e.row>=first&&e.row<last){
                residual[e.row]-=DD::product(e.v,x[e.col]);
                denom[e.row]+=std::abs(e.v*x[e.col]);
            }
        for(int i=first;i<last;++i){
            const double value=out.residual[i]=residual[i].value();
            const double absolute=std::abs(value),error=absolute/(denom[i]+0.002);
            if(!std::isfinite(error)||!std::isfinite(denom[i])||!std::isfinite(value))
                throw std::runtime_error("Beta1 nonfinite linear audit");
            local.raw_error=std::max(local.raw_error,denom[i]>0?absolute/denom[i]:absolute);
            local.max_absolute=std::max(local.max_absolute,absolute);
            if(error>local.error){local.error=error;local.worst_row=i;}
        }
    });
    out.error=out.raw_error=out.max_absolute=0.;out.worst_row=-1;
    for(const auto& local:stats){
        out.raw_error=std::max(out.raw_error,local.raw_error);
        out.max_absolute=std::max(out.max_absolute,local.max_absolute);
        if(local.error>out.error){out.error=local.error;out.worst_row=local.worst_row;}
    }
}
// Rare recovery path: band LU in double-double, with partial pivoting and
// equilibration. Never allocate a dense global matrix or perturb equations.
class WideBandFactor {
    int n=0,lower=0,upper=0,stride=0;
    std::vector<DD> a_;std::vector<double> rows,cols;std::vector<int> piv,edge;
    DD& a(int i,int j){return a_[size_t(i)*stride+j-i+lower];}
    const DD& a(int i,int j)const{return a_[size_t(i)*stride+j-i+lower];}
public:
    double min_pivot=1.;
    template<class Groups> void factor(const Groups& entries,int dim){
        n=dim;lower=upper=0;min_pivot=1.;
        for(const auto& group:entries)for(const auto& e:group){if(e.row<0||e.row>=n||e.col<0||e.col>=n||!std::isfinite(e.v))throw std::runtime_error("Beta1 invalid entry");if(e.v){lower=std::max(lower,e.row-e.col);upper=std::max(upper,e.col-e.row);}}
        if(n<=0)throw std::invalid_argument("Beta1 empty system");
        stride=2*lower+upper+1;a_.assign(size_t(n)*stride,{});rows.assign(n,0.);cols.assign(n,0.);piv.resize(n);edge.resize(n);
        for(const auto& group:entries)for(const auto& e:group)if(e.v)a(e.row,e.col)+=DD(e.v);
        for(int i=0;i<n;++i){int l=std::max(0,i-lower),r=std::min(n-1,i+upper);edge[i]=i;
            for(int j=l;j<=r;++j){rows[i]=std::max(rows[i],std::abs(a(i,j).hi));if(a(i,j).hi!=0.)edge[i]=std::max(edge[i],j);}
            if(!(rows[i]>0))throw std::runtime_error("Beta1 structurally empty row "+std::to_string(i));
            for(int j=l;j<=r;++j){if(a(i,j).hi!=0.||a(i,j).lo!=0.)a(i,j)=a(i,j)/DD(rows[i]);cols[j]=std::max(cols[j],std::abs(a(i,j).hi));}}
        for(double c:cols)if(!(c>0))throw std::runtime_error("Beta1 structurally empty column");
        for(int i=0;i<n;++i)for(int j=std::max(0,i-lower);j<=std::min(n-1,i+upper);++j)if(a(i,j).hi!=0.||a(i,j).lo!=0.)a(i,j)=a(i,j)/DD(cols[j]);
        std::vector<int> active;active.reserve(stride);
        for(int k=0;k<n;++k){int end=std::min(n-1,k+lower),p=k;
            for(int i=k+1;i<=end;++i)if(std::abs(a(i,k).hi)>std::abs(a(p,k).hi))p=i;
            double v=std::abs(a(p,k).hi);if(!std::isfinite(v)||v<1e-29)throw std::runtime_error("Beta1 wide band unresolved pivot row "+std::to_string(k));
            min_pivot=std::min(min_pivot,v);piv[k]=p;
            if(p!=k){int right=std::max({k,edge[k],edge[p]});for(int j=k;j<=right;++j)std::swap(a(k,j),a(p,j));std::swap(edge[k],edge[p]);}
            active.clear();for(int j=k+1;j<=edge[k];++j)if(a(k,j).hi!=0.||a(k,j).lo!=0.)active.push_back(j);
            for(int i=k+1;i<=end;++i){if(a(i,k).hi==0.&&a(i,k).lo==0.)continue;DD f=a(i,k)/a(k,k);a(i,k)=f;if(f.hi==0.&&f.lo==0.)continue;for(int j:active)a(i,j)-=f*a(k,j);edge[i]=std::max(edge[i],edge[k]);}}
    }
    std::vector<double> solve(const std::vector<double>& b)const{
        if(int(b.size())!=n)throw std::invalid_argument("Beta1 wide RHS dimensions");std::vector<DD> x(n);
        for(int i=0;i<n;++i)x[i]=DD(b[i])/DD(rows[i]);
        for(int k=0;k<n;++k){if(piv[k]!=k)std::swap(x[k],x[piv[k]]);for(int i=k+1;i<=std::min(n-1,k+lower);++i)if(a(i,k).hi!=0.||a(i,k).lo!=0.)x[i]-=a(i,k)*x[k];}
        for(int i=n-1;i>=0;--i){for(int j=i+1;j<=edge[i];++j)if(a(i,j).hi!=0.||a(i,j).lo!=0.)x[i]-=a(i,j)*x[j];x[i]=x[i]/a(i,i);}
        std::vector<double> out(n);for(int i=0;i<n;++i){out[i]=(x[i]/DD(cols[i])).value();if(!std::isfinite(out[i]))throw std::runtime_error("Beta1 nonfinite wide correction");}return out;
    }
};
}
