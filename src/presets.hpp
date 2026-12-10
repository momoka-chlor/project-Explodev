#pragma once
#include <algorithm>
#include <cmath>
namespace star::preset {
inline constexpr double reimers_eta=.4, blocker_eta=.05, wr_y=.7, agb_he=.001;
#if defined(__ANDROID__)
inline constexpr double mesh_delta_coeff=2.0;
#else
inline constexpr double mesh_delta_coeff=1.5;
#endif
inline constexpr double varcontrol_target=1e-2, dX_nuc_drop_min_X_limit=2e-3;
// Keep the original remesh agreement tolerance independent of time-step control.
inline constexpr double remesh_agreement_tolerance=2e-3;
inline constexpr double pextra_factor=2, gradT_excess_f1=1e-5, gradT_excess_f2=1e-3, gradT_excess_age_fraction=.999;
inline constexpr double wind_off=.9,wind_on=5,wind_max=20;
inline constexpr double am_nu_visc_factor=.3,am_D_mix_factor=.005;
inline constexpr double D_DSI_factor=1,D_SH_factor=1,D_SSI_factor=1,D_ES_factor=1,D_GSF_factor=1,D_ST_factor=1;
inline constexpr int smooth_D_ST=5,smooth_nu_ST=5,smooth_D_omega=5,smooth_am_nu_rot=5;
inline constexpr double core_threshold=.1;
inline double f(double m){return std::clamp(.001*m,.012,.035);}
inline double f0(double m){return std::clamp(.0002*m,.0024,.007);}
inline double smooth(double x){x=std::clamp(x,0.,1.);return x*x*(3-2*x);}
inline double blend(double a,double b,double x){return a+(b-a)*smooth(x);}
inline double wind_boost(double gamma){return 1+(wind_max-1)*std::clamp((gamma-wind_off)/(wind_on-wind_off),0.,1.);}
// All arguments solar units except T (K), gamma (dimensionless), abundances (mass fractions).
double wind(double m0,double m,double l,double r,double T,double Z,double X,double Y,double hc,double hec,double gamma);
}
