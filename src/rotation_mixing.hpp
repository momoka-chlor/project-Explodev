#pragma once
#include <algorithm>
#include <cmath>
namespace star::rotation_mixing {
// New hydrogen-burning stars start with zero angular momentum. The ramp
// is copied with trial states, so retry/redo/backup cannot consume steps.
inline constexpr int zams_ramp_length=10;
inline bool reached_zams(double xc,double central_h,double central_other,double net_h,double luminosity){
    return xc>1e-4 && central_h>0. && central_h>central_other && luminosity>0. && net_h>=.99*luminosity;
}
inline int next_ramp(int completed,bool zams){
    if(completed>=zams_ramp_length)return zams_ramp_length;
    if(completed<0&&!zams)return -1;
    return std::max(0,completed)+1;
}
inline double ramp_fraction(int completed){
    const double u=std::clamp(double(completed)/zams_ramp_length,0.,1.);
    return u*u*(3.-2.*u);
}

// Approximate diffusive closure, not a literal Heger port.
// Bound ES circulation by r^2/t_KH(r)=L*r^3/(G*m^2), as well as K,
// and suppress it with positive composition buoyancy. No surface-X floor.
inline double es(double K,double omega2,double r,double g,double mass,double L,double G,double limit,double mu_factor,double nm2,bool legacy){
    const double w=std::clamp(omega2*r/g,0.,1.);
    const double old=K*w;
    if(legacy)return old;
    const double thermal=std::max(0.,L)*r*r*r/(G*mass*mass);
    const double barrier=omega2/(omega2+mu_factor*std::max(0.,nm2)+1e-99);
    return std::min(old,limit*thermal*w)*barrier;
}
inline double protect_smoothed(double raw,double smoothed,double omega2,double nm2,double factor){
    const double w=omega2/(omega2+factor*std::max(0.,nm2)+1e-99);
    return smoothed<=raw?smoothed:raw+(smoothed-raw)*w;
}
}
