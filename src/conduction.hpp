#pragma once
#include "physics.hpp"
#include <string>
#include <vector>
namespace star {
struct ConductiveOpacityResult {
    double kappa = 0.0;
    double dlogkap_dlogrho = 0.0;
    double dlogkap_dlogT = 0.0;
    double dlnkap_dzbar = 0.0;
};
void load_conductive_opacity(const std::string& pack_path);
// Legacy S4COND01/S4COND02 data: values are log10(kappa_cond [cm^2/g]).
void install_conductive_opacity(std::vector<double> z, std::vector<double> log_rho,
                                std::vector<double> log_T, std::vector<double> log_kappa);
// Native condtabl.data data: z_log is log10(Zbar), values are log10(chi [erg cm^-1 s^-1 K^-1]).
void install_native_conduction(std::vector<double> z_log, std::vector<double> log_rho,
                             std::vector<double> log_T, std::vector<double> log_chi);
void unload_conductive_opacity();
bool has_conductive_opacity();
ConductiveOpacityResult conductive_opacity_with_derivatives(double rho, double t, const Mix& y,bool composition_derivative=false);
double conductive_opacity(double rho,double t,const Mix& y);
}
