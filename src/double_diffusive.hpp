#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
namespace star {
struct DoubleDiffusive {double diffusion=0;int kind=0;};
// Ledoux stable zone only. Langer 1985 chemical transport (gradT=grad_rad)
// and Kippenhahn et al. 1980 thermohaline chemical transport.
inline DoubleDiffusive double_diffusive(double gr,double ga,double B,double K,double maxD,double asc,double ath){
    if(!(K>=0&&maxD>=0&&std::isfinite(K)&&std::isfinite(maxD)))throw std::domain_error("invalid double-diffusive transport");
    if(gr>ga+B)return {};
    if(B>0&&gr>ga&&asc>0){double d=asc*K/6*(gr-ga)/std::max(1e-14,ga+B-gr);return {std::min(maxD,d),3};}
    if(B<0&&gr<ga&&ath>0){double d=1.5*ath*K*(-B)/std::max(1e-14,ga-gr);return {std::min(maxD,d),4};}
    return {};
}
}
