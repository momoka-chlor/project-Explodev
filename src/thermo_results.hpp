#pragma once

#include "physics.hpp"

namespace star {
enum class ResultMiss { none, outside, unavailable, incompatible };

namespace table_detail {
bool sample_thermo_result(double rho,double t,double x,double z,Gas& out);
bool thermo_response_enabled();
bool thermo_result_composition_only(double rho,double t,double log_t,double x,double z);
std::array<double,3> sample_entropy_result(double rho,double t,double x,double z);
bool lookup_entropy_result(double rho,double t,double x,double z,std::array<double,3>& out);
}

// Derivatives of the actual resident response interpolant, not the EOS
// thermodynamic response fields. Coordinate order: ln T, ln rho, X, Z.
struct ThermoResultGradient { Gas value{}; std::array<Gas,4> partial{}; };
bool lookup_thermo_result_gradient(double rho,double t,double x,double z,ThermoResultGradient& out);
// Only seven fields are consumed by the Newton column bundle.
bool lookup_newton_thermo_gradient(double rho,double t,double x,double z,ThermoResultGradient& out);
bool pure_helm_newton_gradient(double rho,double t,const Mix& y,std::array<Gas,2+NISO>& out);
bool blended_helm_newton_gradient(double rho,double t,const Mix& y,std::array<Gas,2+NISO>& out);
ResultMiss lookup_thermo_result(double rho,double t,double x,double z,Gas& out,bool& at_node);
}
