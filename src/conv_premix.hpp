#pragma once
#include "physics.hpp"
#include <cmath>
#include <stdexcept>
namespace star {
namespace neutrality {
inline bool region_allowed(int region,int lo,int hi,int n){
    return region==0||(region==1&&lo==0)||(region==2&&lo>0&&hi<n-1)||(region==3&&hi==n-1);
}
inline bool unstable(double gradr,double grada,double tol){
    return std::isfinite(gradr)&&std::isfinite(grada)&&grada>0.&&gradr-grada>tol*grada;
}
}
// A full-cell conservative trial mixture. The caller must evaluate EOS/opacity
// and Ledoux stability on the trial state before committing it.
inline Mix premix_average(const std::vector<Mix>& y,const std::vector<double>& dm,int lo,int hi){
    if(lo<0||hi<lo||size_t(hi)>=y.size()||y.size()!=dm.size())throw std::domain_error("invalid premix interval");
    std::array<long double,NISO> sum{};long double mass=0;
    for(int i=lo;i<=hi;i++){
        if(!(dm[i]>0))throw std::domain_error("invalid premix mass");
        mass+=dm[i];for(int k=0;k<NISO;k++)sum[k]+=static_cast<long double>(dm[i])*y[i][k];
    }
    Mix out{};long double baryons=0;
    for(int k=0;k<NISO;k++){out[k]=static_cast<double>(sum[k]/mass);if(!(out[k]>=0))throw std::domain_error("invalid premix abundance");baryons+=A[k]*out[k];}
    if(std::abs(baryons-1)>2e-7L)throw std::domain_error("premix baryon closure");
    return out;
}
}
