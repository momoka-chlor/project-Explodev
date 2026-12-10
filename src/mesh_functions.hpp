#pragma once

#include "physics.hpp"
#include "star.hpp"

#include <vector>

namespace star {

//  mesh monitor functions and local delta_gval_max factors.
// Arrays are ordered from the stellar centre (index 0) to the surface.
struct MeshMonitor {
    std::vector<double> p_function;
    std::vector<double> t_function1;
    std::vector<double> he4_function;
    std::vector<double> delta_gval_max;
    std::vector<int> dominant_burn_channel;
};

// log10_pressure and log10_temperature are already in base-10 logarithms.
// he4_mass_fraction is X(He4), not number abundance.
MeshMonitor build_mesh_monitor(
    const std::vector<double>& log10_pressure,
    const std::vector<double>& log10_temperature,
    const std::vector<double>& he4_mass_fraction,
    const std::vector<std::array<double, NPOWER>>& power_channels,
    const MeshControls& controls,
    const std::vector<double>& gas_pressure_fraction = {});

double effective_mesh_delta(
    double standard_delta,
    double central_log10_temperature,
    const MeshControls& controls);

} // namespace star
