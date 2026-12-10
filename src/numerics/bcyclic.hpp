#pragma once
// Source: star_bcyclic.f90, bcyclic_factor/cycle_onestep,
// bcyclic_solve/cycle_rhs/cycle_solve. LGPL-3.0-or-later upstream.
// Surface-first block cyclic elimination, adapted to center-first C++ rows.
// Dense factor is the default non-DGESVX branch (partial-pivot LU).
#include <algorithm>
#include <cmath>
#include <vector>
#include <stdexcept>
namespace star::numerics {
class BCyclicFactor {
    using V=std::vector<double>;
    struct Dense {
        int w=0; V a; std::vector<int> piv;
        void factor(V m,int n) {
            w=n;a=std::move(m);piv.resize(w);
            for(int k=0;k<w;++k){
                int p=k;for(int i=k+1;i<w;++i)if(std::abs(a[i*w+k])>std::abs(a[p*w+k]))p=i;
                if(a[p*w+k]==0.||!std::isfinite(a[p*w+k]))throw std::runtime_error("bcyclic: singular diagonal block");
                piv[k]=p;
                if(p!=k)for(int j=0;j<w;++j)std::swap(a[p*w+j],a[k*w+j]);
                for(int i=k+1;i<w;++i){a[i*w+k]/=a[k*w+k];for(int j=k+1;j<w;++j)a[i*w+j]-=a[i*w+k]*a[k*w+j];}
            }
        }
        V solve(V x)const{
            for(int k=0;k<w;++k)if(piv[k]!=k)std::swap(x[k],x[piv[k]]);
            for(int k=0;k<w;++k)for(int i=k+1;i<w;++i)x[i]-=a[i*w+k]*x[k];
            for(int k=w-1;k>=0;--k){for(int j=k+1;j<w;++j)x[k]-=a[k*w+j]*x[j];x[k]/=a[k*w+k];if(!std::isfinite(x[k]))throw std::runtime_error("bcyclic: nonfinite solution");}
            return x;
        }
        V negative_inverse_product(const V& m)const{
            V out(w*w);for(int j=0;j<w;++j){V c(w);for(int i=0;i<w;++i)c[i]=m[i*w+j];c=solve(std::move(c));for(int i=0;i<w;++i)out[i*w+j]=-c[i];}return out;
        }
    };
    struct Node {V l,d,u;Dense lu;};
    struct Odd {int k;V l,u;};
    struct Level {int stride;std::vector<Odd> odd;};
    int w=0,n=0;std::vector<Node> nodes;std::vector<Level> levels;
    void add_product(V& a,const V& b,const V& c)const{
        for(int i=0;i<w;++i)for(int j=0;j<w;++j){double v=0.;for(int k=0;k<w;++k)v+=b[i*w+k]*c[k*w+j];a[i*w+j]+=v;}
    }
    void add_vector(V& a,const V& b,const V& c)const{
        for(int i=0;i<w;++i){double v=0.;for(int j=0;j<w;++j)v+=b[i*w+j]*c[j];a[i]+=v;}
    }
public:
    template<class Entries,class Dispatch> void factor(const Entries& entries,int width,int zones,Dispatch dispatch){
        w=width;n=zones;if(w<1||n<1)throw std::invalid_argument("bcyclic: dimensions");
        nodes.assign(n,{});levels.clear();
        for(auto& a:nodes){a.l.assign(w*w,0.);a.d=a.l;a.u=a.l;}
        for(const auto& group:entries)for(const auto& e:group){
            if(e.row<0||e.col<0||e.row>=n*w||e.col>=n*w||!std::isfinite(e.v))throw std::runtime_error("bcyclic: invalid Jacobian entry");
            if(e.v==0.)continue;
            int r=n-1-e.row/w,c=n-1-e.col/w;
            if(std::abs(r-c)>1)throw std::runtime_error("bcyclic: non-block-tridiagonal Jacobian");
            auto& b=c<r?nodes[r].l:c>r?nodes[r].u:nodes[r].d;
            b[(e.row%w)*w+e.col%w]+=e.v;
        }
        for(int h=1;h<n;h*=2){
            Level lev;lev.stride=h;
            for(int k=0;k<n;k+=2*h)lev.odd.push_back({k,nodes[k].l,nodes[k].u});
            dispatch((n+h-1)/(2*h),[&](int j){
                int k=h+2*h*j;auto& a=nodes[k];a.lu.factor(a.d,w);
                a.l=a.lu.negative_inverse_product(a.l);
                a.u=a.lu.negative_inverse_product(a.u);
            });
            dispatch(int(lev.odd.size()),[&](int j){
                const auto& o=lev.odd[j];int k=o.k;auto& a=nodes[k];a.l.assign(w*w,0.);a.u.assign(w*w,0.);
                if(k+h<n){add_product(a.d,o.u,nodes[k+h].l);add_product(a.u,o.u,nodes[k+h].u);}
                if(k>=h){add_product(a.d,o.l,nodes[k-h].u);add_product(a.l,o.l,nodes[k-h].l);}
            });
            levels.push_back(std::move(lev));
        }
        nodes[0].lu.factor(nodes[0].d,w);
    }
    template<class Dispatch> V solve(const V& rhs,Dispatch dispatch)const {
        if(int(rhs.size())!=w*n||n<1)throw std::invalid_argument("bcyclic: RHS dimensions");
        std::vector<V> b(n,V(w));
        for(int k=0;k<n;++k)std::copy_n(rhs.begin()+(n-1-k)*w,w,b[k].begin());
        for(const auto& lev:levels){
            int h=lev.stride;
            dispatch((n+h-1)/(2*h),[&](int j){int k=h+2*h*j;b[k]=nodes[k].lu.solve(std::move(b[k]));});
            dispatch(int(lev.odd.size()),[&](int j){
                const auto& o=lev.odd[j];int k=o.k;
                // rhs_odd -= L_odd D_even^-1 rhs_even, and similarly U.
                V t(w,0.);
                if(k+h<n)add_vector(t,o.u,b[k+h]);
                if(k>=h)add_vector(t,o.l,b[k-h]);
                for(int i=0;i<w;++i)b[k][i]-=t[i];
            });
        }
        b[0]=nodes[0].lu.solve(std::move(b[0]));
        for(auto it=levels.rbegin();it!=levels.rend();++it){
            int h=it->stride;
            dispatch((n+h-1)/(2*h),[&](int j){
                int k=h+2*h*j;
                if(k+h<n)add_vector(b[k],nodes[k].u,b[k+h]);
                add_vector(b[k],nodes[k].l,b[k-h]);
            });
        }
        V x(rhs.size());for(int k=0;k<n;++k)std::copy_n(b[k].begin(),w,x.begin()+(n-1-k)*w);
        return x;
    }
};
}
