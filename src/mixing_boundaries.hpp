#pragma once
#include <algorithm>
#include <array>
#include <cmath>

namespace star::mixing_boundary {

enum class Edit { none, suppress_singleton, connect_gap };

// A topology edit is chemical only. The thermal equation continues to use
// the physical Ledoux sign and its continuous MLT closure.
inline Edit topology(std::array<int,3> kind, double margin,
                     double log_pressure_span, double composition_jump,
                     bool quiet){
    if(!quiet||!std::isfinite(margin)||!(log_pressure_span>0.&&log_pressure_span<=.05)||
       !(composition_jump<=.004))return Edit::none;
    if(kind[1]==1&&kind[0]!=1&&kind[2]!=1&&margin>0.&&margin<=.01)
        return Edit::suppress_singleton;
    if(kind[1]==0&&kind[0]==1&&kind[2]==1&&margin<=0.&&margin>=-.0125)
        return Edit::connect_gap;
    return Edit::none;
}

// For the old connected pair, reconstruct toward its mass weighted mean.
// k = theta*(mL*mR)/(mL+mR)/dt. Implicitly this damps the two-cell
// contrast by 1/(1+theta), preserves inventory, and cannot overshoot.
inline double reconstruct_face(bool formerly_connected,bool newly_stable,
                               double stable_margin,double composition_jump,
                               double left,double right,double dt,double previous_dt){
    if(!formerly_connected||!newly_stable||
       !(stable_margin>=0.&&stable_margin<.05)||
       !(composition_jump>1e-10&&composition_jump<=.003)||
       !(left>0.&&right>0.&&dt>0.&&previous_dt>0.))return 0.;
    const double small=std::min(left,right),large=std::max(left,right);
    const double fraction=.20*(1.-stable_margin/.05)*std::min(1.,previous_dt/dt);
    return fraction*(small/(1.+small/large))/dt;
}
}
