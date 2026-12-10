#pragma once
#include "physics.hpp"
#include <algorithm>
#include <cmath>
#include <functional>
namespace star {
struct PMSPoint {double m,r,t,rho;};
struct PMSSeed {std::vector<PMSPoint> points; double luminosity,central_density,central_temperature;};
// Surface acceleration in cgs. Hold the returned alpha fixed during a solve.
inline double gravity_mlt_alpha(double log_gsurf) {
    return 1.5 + 0.5 * std::clamp(log_gsurf / 4.5, 0.0, 1.0);
}
// PMS construction; luminosity in erg/s, all profile variables cgs.
PMSSeed build_pre_ms(double mass, double alpha, const Mix& composition,double tc=2e5,const std::function<bool()>& cancelled={},bool gravity_mlt=false);
struct MLTResult {
    double grad;
    double velocity;
    double diffusion;
    double efficiency;
};

MLTResult cox_mlt(
    double radgrad,
    const Gas& gas,
    double rho,
    double t,
    double kap,
    double g,
    double r,
    double alpha, double ledoux=0., bool validation_only=false, double face_scale_height=-1.
);

double transport_gradient(double radgrad,const Gas& gas,double rho,double t,double kap,double g,double r,double alpha,double ledoux=0.);
}
