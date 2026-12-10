#pragma once
namespace star::numerics {
struct TdcControls {
    double alpha_C=1.,alpha_S=1.,alpha_D=1.,alpha_R=0.,alpha_Pt=0.;
    double mlt_Pturb_factor=0.,alpha_M=0.;
    bool explicit_mlt_vc_in_momentum=false;
    bool include_mlt_correction=true,enthalpy_flux_limiter=false;
    bool include_eturb_in_energy_equation=false;
};
}
