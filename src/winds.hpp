#pragma once

#include <array>
#include <string_view>

namespace star::preset {
enum class WindScheme { legacy, off, vink01, vink25, vink21, vink11, nieuwenhuijzen,
                        dejager, vw93, blocker, reimers, vanloon, grafener, kudritzki, cs11 };
inline constexpr const char* wind_names[]={
    "legacy","off","Vink01","Vink25","Vink21","Vink11","Nieuwenhuijzen",
    "deJager","VW93","Blocker","Reimers","vanLoon","Grafener","Kudritzki","CS11"
};
inline constexpr size_t wind_scheme_count=sizeof(wind_names)/sizeof(*wind_names);
struct WindSlot {
    WindScheme scheme=WindScheme::legacy;
    double scaling_factor=1., eta_factor=1.;
};
struct WindControls {
    // RGB, AGB, hot H-poor, hot H-rich.
    std::array<WindSlot,4> slots{};
    double hot_start=8000., hot_end=12000., poor_h=.35, rich_h=.45;
    double fe_ratio=-1., rotation_days=0.;
    bool active() const {
        for(const auto& slot:slots)
            if(slot.scheme!=WindScheme::legacy||slot.scaling_factor!=1.)return true;
        return false;
    }
};
struct WindState {
    double initial_mass,mass,luminosity,radius,temperature,initial_z,surface_h,surface_he;
    double center_h,center_he,co_core_fraction,h_power,he_power,central_he_power;
    double opacity_gamma,rotation_days,carbon_to_oxygen,wr_temperature;
};
double configured_wind(const WindControls&,const WindState&);
}
