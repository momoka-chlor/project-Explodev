#pragma once
#include <algorithm>
#include <cmath>
namespace star::ms_phase {
inline double smooth01(double x) noexcept {
    const double u=std::clamp(x,0.,1.); return u*u*(3.-2.*u);
}
// Core H-burning, not age, initial mass or surface temperature. No shell-only activation.
inline double weight(double xc,double center_h,double center_other,double lh_over_l) noexcept {
    if(!(std::isfinite(xc)&&std::isfinite(center_h)&&std::isfinite(center_other)&&std::isfinite(lh_over_l))||
       xc<=1e-4||center_h<=0.||center_h<=center_other||lh_over_l<=.9)return 0.;
    return smooth01((xc-1e-4)/9e-4)*smooth01((lh_over_l-.9)/.09);
}
inline double history_clock(double w,double reference,double accepted_ratio,double target,double last,double next) noexcept {
    if(!(w>0.&&reference>0.&&last>0.&&next>0.&&std::isfinite(accepted_ratio)&&accepted_ratio>=0.))return 1.;
    const double progress=accepted_ratio*target/reference*(next/last);
    if(!std::isfinite(progress))return 1.;
    return 1.+w*(std::clamp(progress,0.,4.)-1.);
}
inline double merge_limit(double baseline,double limit,double w) noexcept {
    return baseline+w*(std::min(baseline,limit)-baseline);
}
}
