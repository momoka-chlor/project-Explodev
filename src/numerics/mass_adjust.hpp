#pragma once
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <vector>
namespace star::numerics {
// adjust_mass.f90::revise_q_and_dq (merged 608–833).
struct MassAdjustControls {
    double max_logT_for_k_below_const_q=5.,max_q_for_k_below_const_q=1.,min_q_for_k_below_const_q=.999;
    double max_logT_for_k_const_mass=6.,max_q_for_k_const_mass=1.,min_q_for_k_const_mass=.995;
};
struct MassAdjustPlan {
    std::vector<long double> dq;
    size_t kA=0,kB=0;
    long double outer_frac_sub1=0.,mid_frac_sub1=0.,inner_frac_sub1=0.;
};
inline MassAdjustPlan revise_q_and_dq(const MassAdjustControls& c, const std::vector<double>& old_dq,
    const std::vector<double>& lnT,const std::vector<int>& dominant,long double old_mass,long double new_mass){
    const size_t n=old_dq.size();
    if(n<6||lnT.size()!=n||dominant.size()!=n||!(old_mass>0&&new_mass>0))throw std::domain_error("invalid mass adjustment inputs");
    MassAdjustPlan p; p.dq.assign(old_dq.begin(),old_dq.end());
    for(size_t k=0;k<n;++k)if(!std::isfinite(p.dq[k])||p.dq[k]<=0||!std::isfinite(lnT[k]))throw std::domain_error("invalid mass adjustment cell");
    const auto sum=std::accumulate(p.dq.begin(),p.dq.end(),0.L);
    for(auto& d:p.dq)d/=sum;
    std::vector<long double> xq(n,0.);
    for(size_t k=1;k<n;++k)xq[k]=xq[k-1]+p.dq[k-1];
    const long double ratio=old_mass/new_mass, dqacc=(new_mass-old_mass)/new_mass;
    const double maxT=*std::max_element(lnT.begin(),lnT.end());
    const double TA=std::min(maxT,c.max_logT_for_k_below_const_q*std::log(10.));
    const double TB=std::min(maxT,c.max_logT_for_k_const_mass*std::log(10.));
    for(size_t k=4;k<n-1;++k){p.kA=k; if(1-xq[k]>ratio)continue; if(1-xq[k]<=c.min_q_for_k_below_const_q||lnT[k]>=TA)break;}
    for(size_t k=p.kA+1;k<n;++k){p.kB=k;if(1-xq[k]>c.max_q_for_k_const_mass)continue;if(1-xq[k]<=c.min_q_for_k_const_mass||lnT[k]>=TB)break;}
    const auto xqA=xq[p.kA];long double qfrac=1.;
    for(;;){
        const auto xqB=xq[p.kB];qfrac=(dqacc+xqB*ratio-xqA)/std::max(1e-99L,xqB-xqA);
        if(p.kB==n-1)break;
        if(p.kB-p.kA>10){
            if(qfrac>.67L&&qfrac<1.5L)break;
            if(qfrac>.5L&&qfrac<2.L&&dominant[p.kB]!=dominant[p.kB+1]){p.kB-=5;break;}
        }
        ++p.kB;
    }
    if(!(qfrac>0&&std::isfinite(qfrac)))throw std::domain_error("mass adjustment invalid transition fraction");
    for(size_t k=p.kA;k<p.kB;++k)p.dq[k]*=qfrac;
    for(size_t k=p.kB;k<n;++k)p.dq[k]*=ratio;
    const long double renorm=1.L/std::accumulate(p.dq.begin(),p.dq.end(),0.L);
    for(auto& d:p.dq)d*=renorm;
    p.outer_frac_sub1=renorm/ratio-1.L;
    p.mid_frac_sub1=renorm*qfrac/ratio-1.L;
    p.inner_frac_sub1=renorm-1.L;
    return p;
}
inline long double compute_prev_mesh_dm(const MassAdjustPlan& p,size_t k,long double dm,long double dm_before){
    const auto frac=k<p.kA?p.outer_frac_sub1:k<p.kB?p.mid_frac_sub1:p.inner_frac_sub1;
    return dm-frac*dm_before;
}
inline std::vector<double> mass_faces(const MassAdjustPlan& p,double new_mass){
    std::vector<double> faces(1,0.);long double mass=0.;
    for(auto it=p.dq.rbegin();it!=p.dq.rend();++it){mass+=*it*new_mass;faces.push_back(double(mass));}
    faces.back()=new_mass;
    for(size_t k=1;k<faces.size();++k)if(!(faces[k]>faces[k-1]))throw std::domain_error("mass adjustment collapsed face");
    return faces;
}
}
