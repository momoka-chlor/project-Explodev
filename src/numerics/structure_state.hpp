#pragma once
#include "solver_controls.hpp"
#include <array>
#include <cmath>
#include <vector>
#include <stdexcept>
namespace star::numerics {
inline const char* structural_domain(const Controls& c,double lnT,double lnd,double lnT_start,double lnd_start) {
    const double ln10=std::log(10.);
    if(!std::isfinite(lnT)||!std::isfinite(lnd))return "bad num for T or rho";
    const bool gate=c.min_logT_for_hydro_mtx_max_allowed<ln10*std::min(lnT,lnT_start);
    if(gate&&std::abs(lnT-lnT_start)>ln10*c.hydro_mtx_max_allowed_abs_dlogT)return "abs(dlogT) > hydro_mtx_max_allowed_abs_dlogT";
    if(gate&&lnT>ln10*c.hydro_mtx_max_allowed_logT)return "logT > hydro_mtx_max_allowed_logT";
    if(lnT<ln10*c.hydro_mtx_min_allowed_logT)return "logT < hydro_mtx_min_allowed_logT";
    if(lnd<ln10*c.hydro_mtx_min_allowed_logRho)return "logRho < hydro_mtx_min_allowed_logRho";
    if(gate&&lnd>ln10*c.hydro_mtx_max_allowed_logRho)return "logRho > hydro_mtx_max_allowed_logRho";
    if(gate&&std::abs(lnd-lnd_start)>ln10*c.hydro_mtx_max_allowed_abs_dlogRho)return "abs(dlogRho) > hydro_mtx_max_allowed_abs_dlogRho";
    if(!std::isfinite(std::exp(lnT))||!std::isfinite(std::exp(lnd)))return "bad num for T or rho";
    return nullptr;
}
template<class Grid> void edit_lnR(Grid& x,const std::vector<double>& dm,double radius_unit,double R_center=0.) {
    if(x.size()!=dm.size()||!(radius_unit>0.))throw std::invalid_argument("edit_lnR dimensions");
    const double four_thirds_pi=4.*std::acos(-1.)/3.;
    double vol=four_thirds_pi*R_center*R_center*R_center;
    for(size_t i=0;i<x.size();++i){
        vol+=dm[i]/std::exp(x[i][3]);
        if(!(vol>0.&&std::isfinite(vol)))throw std::domain_error("edit_lnR nonfinite volume");
        x[i][0]=std::log(vol/four_thirds_pi)/3.-std::log(radius_unit);
    }
}
}
