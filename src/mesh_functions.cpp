#include "mesh_functions.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace star {
namespace {

double burn_delta_factor(double slope, const MeshControls& c) {
    if (slope <= c.mesh_dlog_eps_dlogP_full_off) return 1.0;
    if (slope >= c.mesh_dlog_eps_dlogP_full_on)
        return c.mesh_dlog_eps_dlogP_extra;
    const double f = (slope - c.mesh_dlog_eps_dlogP_full_off) /
        (c.mesh_dlog_eps_dlogP_full_on - c.mesh_dlog_eps_dlogP_full_off);
    return 1.0 - (1.0 - c.mesh_dlog_eps_dlogP_extra) * f;
}

} // namespace

double effective_mesh_delta(
    double standard_delta,
    double central_log10_temperature,
    const MeshControls& c) {
    if (!(standard_delta > 0.0) || !std::isfinite(standard_delta) ||
        !std::isfinite(central_log10_temperature))
        throw std::invalid_argument("invalid global mesh delta or central temperature");

    if (central_log10_temperature <= c.logT_max_for_standard_mesh_delta_coeff)
        return standard_delta;
    if (central_log10_temperature >= c.logT_min_for_highT_mesh_delta_coeff)
        return c.mesh_delta_coeff_for_highT;

    const double f = (central_log10_temperature -
        c.logT_max_for_standard_mesh_delta_coeff) /
        (c.logT_min_for_highT_mesh_delta_coeff -
        c.logT_max_for_standard_mesh_delta_coeff);
    return standard_delta * (1.0 - f) + c.mesh_delta_coeff_for_highT * f;
}

MeshMonitor build_mesh_monitor(
    const std::vector<double>& log10_pressure,
    const std::vector<double>& log10_temperature,
    const std::vector<double>& he4_mass_fraction,
    const std::vector<std::array<double, NPOWER>>& power_channels,
    const MeshControls& c, const std::vector<double>& gas_pressure_fraction) {
    const std::size_t n = log10_pressure.size();
    if (log10_temperature.size() != n || he4_mass_fraction.size() != n ||
        power_channels.size() != n)
        throw std::invalid_argument("mesh monitor input arrays have inconsistent sizes");
    if (!c.valid())
        throw std::invalid_argument("invalid Stage8 mesh controls");

    MeshMonitor out;
    out.p_function.resize(n);
    out.t_function1.resize(n);
    out.he4_function.resize(n);
    out.delta_gval_max.assign(n, 1.0);
    out.dominant_burn_channel.assign(n, -1);
    if(c.mesh_Pgas_div_P_exponent!=0.){
        if(gas_pressure_fraction.size()!=n)throw std::invalid_argument("missing gas pressure fraction for mesh factor");
        for(std::size_t i=0;i<n;++i){
            const double beta=gas_pressure_fraction[i];
            if(!(beta>0.)||!std::isfinite(beta))throw std::domain_error("invalid gas pressure fraction for mesh factor");
            out.delta_gval_max[i]=std::pow(beta,c.mesh_Pgas_div_P_exponent);
        }
    }

    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(log10_pressure[i]) ||
            !std::isfinite(log10_temperature[i]) ||
            !std::isfinite(he4_mass_fraction[i]))
            throw std::domain_error("nonfinite input to mesh monitor");
        out.p_function[i] = c.P_function_weight * log10_pressure[i];
        out.t_function1[i] = c.T_function1_weight * log10_temperature[i];
        out.he4_function[i] = c.He4_function_weight * c.x_sensitivity *
            std::log10(std::max(0.0, he4_mass_fraction[i]) + c.He4_function_param);
    }

    // Port of adjust_mesh_support::do1_dlog_eps_dlogP_coef:
    // only the locally dominant positive nuclear category contributes. The
    // resulting factor is applied to this zone, its inner neighbour and its
    // outer neighbour, as in the support routine.
    const double eps_min = std::pow(10.0, c.mesh_dlog_eps_min_for_extra);
    for (int ii=int(n)-2; ii>=0; --ii) {
        const std::size_t i=static_cast<std::size_t>(ii);
        int dominant = -1;
        double eps = 0.0;
        for (int ch = 0; ch < NPOWER; ++ch) {
            const double candidate = std::max(0.0, power_channels[i][static_cast<std::size_t>(ch)]);
            if (candidate > eps) {
                eps = candidate;
                dominant = ch;
            }
        }
        out.dominant_burn_channel[i] = dominant;
        if (dominant < 0 || eps < eps_min) continue;

        if(c.mesh_dlog_eps_dlogP_extra<=0.||c.mesh_dlog_eps_dlogP_extra>=1.)continue;
        for(int ch=0;ch<NPOWER;++ch){
            if(power_channels[i][ch]!=eps)continue;
            const double eps_previous=power_channels[i+1][ch];
            if(eps_previous<eps_min)continue;
            const double dlog_p=log10_pressure[i]-log10_pressure[i+1];
            if(std::abs(dlog_p)<1e-50)continue;
            const double dlog_eps=std::abs(std::log10(eps/eps_previous));
            const double slope=dlog_eps/dlog_p;
            if(!std::isfinite(slope))throw std::domain_error("nonfinite nuclear sensitivity in mesh monitor");
            if(slope<=c.mesh_dlog_eps_dlogP_full_off)continue;
            const double raw=burn_delta_factor(slope,c);
            const double factor=c.eps_sensitivity==1.?raw:std::pow(raw,c.eps_sensitivity);
            out.delta_gval_max[i]=std::min(out.delta_gval_max[i],factor);
            out.delta_gval_max[i+1]=std::min(out.delta_gval_max[i+1],factor);
            if(i>0)out.delta_gval_max[i-1]=std::min(out.delta_gval_max[i-1],factor);
        }
    }

    //  three-point smoothing, bounded to at most three passes.
    const int iterations = std::clamp(c.mesh_delta_coeff_factor_smooth_iters, 0, 3);
    const int passes=iterations==0?0:2*iterations-1;
    for (int pass = 0; pass < passes && n > 2; ++pass) {
        const auto previous = out.delta_gval_max;
        out.delta_gval_max.front() =
            (2.0 * previous.front() + previous[1]) / 3.0;
        for (std::size_t i = 1; i + 1 < n; ++i)
            out.delta_gval_max[i] =
                (previous[i - 1] + previous[i] + previous[i + 1]) / 3.0;
        out.delta_gval_max.back() =
            (2.0 * previous.back() + previous[n - 2]) / 3.0;
    }

    return out;
}

} // namespace star
