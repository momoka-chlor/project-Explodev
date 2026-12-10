#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
namespace star::numerics {
// star_utils.f90::set_energy_eqn_scal (merged 124321–124340).
inline double set_energy_eqn_scal(bool surface,double dt,double energy_start,double dm,double total_internal_energy_old,double dedt_eqn_r_scale){
    if(!(dt>0.&&energy_start>0.&&dm>0.&&total_internal_energy_old>0.))throw std::domain_error("invalid energy equation scale input");
    double scal=surface?1e-6:1.;
    if(dedt_eqn_r_scale>0.)scal=std::min(scal,(energy_start*dm/total_internal_energy_old)*dedt_eqn_r_scale);
    scal*=dt/energy_start;
    if(!(scal>0.&&std::isfinite(scal)))throw std::domain_error("invalid energy equation scale");
    return scal;
}
}
