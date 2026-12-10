#pragma once
#include <string>
#include <array>
#include <functional>
#include <iosfwd>
#include <optional>
#include "custom_star.hpp"
#include "winds.hpp"
#include "presets.hpp"
#include "numerics/solver_controls.hpp"
#include "numerics/mass_adjust.hpp"
namespace star {
struct Result {std::string summary,history,profile,kipp,stop;};
struct MeshControls {
    //  global resolution transition at high central temperature.
    double mesh_delta_coeff_for_highT=3.0;
    double logT_max_for_standard_mesh_delta_coeff=9.0;
    double logT_min_for_highT_mesh_delta_coeff=9.5;

    //  mesh functions: weighted log P, log T, and log10(X(He4)+param).
    double P_function_weight=40.0;
    double T_function1_weight=110.0;
    double He4_function_weight=30.0;
    double He4_function_param=0.01;
    double internal_energy_weight=0.,temperature2_weight=0.,radius_weight=0.,mass_weight=0.;
    double gradT_weight=0.,opacity_weight=0.,optical_depth_weight=0.,rotation_weight=0.;
    std::array<double,10> abundance_weight{};

    //  dominant nuclear-category sensitivity control.
    double mesh_Pgas_div_P_exponent=0.;
    double mesh_dlog_eps_min_for_extra=-2.0;
    double mesh_dlog_eps_dlogP_full_off=1.0;
    double mesh_dlog_eps_dlogP_full_on=4.0;
    double mesh_dlog_eps_dlogP_extra=0.25;
    int mesh_delta_coeff_factor_smooth_iters=3;

    static constexpr int default_max_allowed_nz=8192;
    int max_allowed_nz=default_max_allowed_nz;
    double max_dq=.01, min_dq_for_split=1e-14, max_center_cell_dq=1e-7, max_surface_cell_dq=1e-12;
    double mesh_max_allowed_ratio=2.5;
    double min_dq=1e-14,min_dq_for_xa=1e-14,min_dq_for_xa_convective=1e-6,min_dq_for_logT=1e-14,min_surface_cell_dq=1e-99;
    double mesh_min_dlnR=1e-9,mesh_min_dr_div_cs=-1.,mesh_min_dr_div_dRstar=-1.;
    int max_num_subcells=2,max_num_merge_cells=2,max_num_merge_surface_cells=2;
    int mesh_min_k_old_for_split=0,mesh_max_k_old_for_split=999999999;
    bool mesh_ok_to_merge=true,merge_if_dlnR_too_small=false,merge_if_dr_div_cs_too_small=true,merge_if_dr_div_dRstar_too_small=true;
    bool use_hydro_merge_limits_in_mesh_plan=false,merge_amr_du_div_cs_limit_only_for_compression=false,merge_amr_inhibit_at_jumps=false;
    double merge_amr_max_abs_du_div_cs=.1;
    double max_delta_x_for_merge=0.1;
    // New optional tuning controls. -1 selects the original phase-dependent D policy.
    static constexpr double default_boundary_sensitivity=1.;
    double x_sensitivity=1., eps_sensitivity=1., d_sensitivity=-1.;
    struct BoundaryProfile {double factor=1., distance=.2;};
    BoundaryProfile conv_boundary[4][4];
    double boundary_sensitivity=default_boundary_sensitivity;
    double h_power_fraction=.08, h_front_cells=12.;
    double h_depletion_abs=.04, h_depletion_rel=.35, h_lte=.02;
    bool debug_valid() const noexcept {
        return x_sensitivity>=.1&&x_sensitivity<=10&&eps_sensitivity>=0&&eps_sensitivity<=4&&
            d_sensitivity>=-1&&d_sensitivity<=10&&(d_sensitivity>=0||d_sensitivity==-1)&&boundary_sensitivity>=.25&&boundary_sensitivity<=8&&
            h_power_fraction>=.01&&h_power_fraction<=.25&&h_front_cells>=4&&h_front_cells<=64&&
            h_depletion_abs>=.005&&h_depletion_abs<=.1&&h_depletion_rel>=.05&&h_depletion_rel<=.9&&h_lte>=.002&&h_lte<=.05;
    }

    bool valid() const noexcept {
        return debug_valid() && mesh_delta_coeff_for_highT>0.0 &&
            logT_min_for_highT_mesh_delta_coeff>logT_max_for_standard_mesh_delta_coeff &&
            P_function_weight>=0.0 && T_function1_weight>=0.0 &&
            He4_function_weight>=0.0 && He4_function_param>0.0 &&
            mesh_dlog_eps_dlogP_full_on>mesh_dlog_eps_dlogP_full_off &&
            mesh_dlog_eps_dlogP_full_off>=0.0 &&
            mesh_dlog_eps_dlogP_extra>0.0 && mesh_dlog_eps_dlogP_extra<=1.0 &&
            mesh_dlog_eps_min_for_extra>=-50.0 && mesh_dlog_eps_min_for_extra<=50.0 &&
            mesh_delta_coeff_factor_smooth_iters>=0 && mesh_delta_coeff_factor_smooth_iters<=3 &&
            max_allowed_nz>=64 && max_allowed_nz<=default_max_allowed_nz &&
            max_dq>0 && min_dq_for_split>0 && max_center_cell_dq>=min_dq_for_split && max_surface_cell_dq>=min_dq_for_split && mesh_max_allowed_ratio>=2 &&
            max_delta_x_for_merge>0.0 && max_delta_x_for_merge<=1.0;
    }
};
struct MixingControls {
    double f=-1., f0=-1.; // -1: original mass-dependent prescription
    int rotational_mixing_scheme=1;
    double D_DSI_factor=1., D_SH_factor=1., D_SSI_factor=1., D_ES_factor=1., D_GSF_factor=1., D_ST_factor=1.;
    double am_D_mix_factor=.005, am_nu_visc_factor=.3;
    double rotation_mu_barrier_factor=1., rotation_es_thermal_limit_factor=1.;
    int smooth_D_ST=5,smooth_nu_ST=5,smooth_D_omega=5,smooth_am_nu_rot=5;
    double overshoot_f(double m)const{return f<0.?preset::f(m):f;}
    double overshoot_f0(double m)const{return f0<0.?preset::f0(m):f0;}

    bool thermohaline=false;
    bool do_conv_premix=false;
    bool convective_neutrality=false; // experimental predictive diffusion
    int neutrality_region=1; // 0 all, 1 core, 2 detached, 3 envelope
    int neutrality_max_cells=16;
    double neutrality_tolerance=1e-4;
    double alpha_semiconvection=0.1;
    double thermohaline_coeff=2.;
    bool remove_mixing_singletons=true;
    double min_convective_gap=-1., min_semiconvection_gap=-1.;
    double min_thermohaline_gap=-1., min_thermohaline_dropout=-1.;
};
struct StepThreshold {
    double soft=-1.,hard=-1.;
    bool active() const {return soft>0.||hard>0.;}
};
struct NuclearPowerLimits {
    double soft=-1.,hard=-1.,drop_factor=1.,min_log=2.5,relative_dex=3.;
};
struct AbundanceStepLimits {
    StepThreshold absolute,relative;
    double absolute_min=1e99,relative_min=1e99;
    bool decreases_only=true;
};
struct LocalChangeLimit { double soft,hard,min_log; };
struct SolverControls {
    numerics::Controls coupled_newton;
    LocalChangeLimit local_change[5]={{.5,-1.,1e99},{1.,-1.,1e99},
        {1.,-1.,1e99},{.1,-1.,1e99},{.5,-1.,1e99}};
    double hg_convective_growth_soft=.02, hg_convective_teff_soft=.003, hg_convective_teff_hard=.009;
    bool ms_gradient_protection=true; // runtime-only core H burning mesh policy
    double ms_mesh_dx_target=.003, ms_mesh_merge_dx=.004;
    double ms_boost_reference_varcontrol=.03; // structural-progress history clock, core H burning only; <=0 disables
    double varcontrol_hard_ratio=1e99,min_allowed_varcontrol_target=1e-10,time_delta_coeff=1.;
    double nuclear_depletion_limit=.05, nuclear_depletion_hard_limit=1e99;
    double energy_error_limit=-1., energy_error_hard_limit=-1.;

    NuclearPowerLimits nuclear_power[4]={{-1.,-1.,1.,1.5,3.},{.025,-1.,1.,2.5,3.},{},{-1.,-1.,1.,.5,0.}};
    StepThreshold central_structure[3]={{.01,-1.},{.05,-1.},{}};
    StepThreshold central_abundance[6]={{.01,.05},{.01,.05},{.01,.05},{.01,.05},{.01,.05},{.01,.05}};
    StepThreshold central_log_abundance[6]={{.05,-1.},{.1,-1.},{.1,-1.},{},{1e99,-1.},{1e99,-1.}};
    StepThreshold central_relative_abundance{.1,-1.};
    double central_relative_min=-5.,central_relative_max=0.;
    bool central_relative_drop_only=false;
    double central_log_abundance_min[6]={-6.,-6.,-5.,-5.,-5.,-5.};
    double central_log_abundance_max[6]={0.,0.,0.,0.,0.,0.};
    bool central_log_abundance_drop_only[6]={false,false,false,false,false,false};
    AbundanceStepLimits abundance_change[4]={
        {{},{.9,-1.},1e99,1e-3,true},{{},{.9,-1.},1e99,1e-3,true},{},{}};
    double abundance_mix_distance=1e-4;
    StepThreshold surface_luminosity{.1,-1.},effective_temperature{.01,-1.},hr_distance;
    double surface_luminosity_min=-100.,hr_luminosity_weight=1.,hr_temperature_weight=1.;
    StepThreshold local_luminosity,local_nuclear_rate,local_nuclear_category;
    double local_luminosity_min=1e99,local_category_min_log=-1.,nuclear_mix_distance=1e-6;
    std::array<bool,NPOWER> limit_nuclear_category{true,true,true,true,true,true,true,true,true,true,true};
    StepThreshold high_temperature_ye{99.,-1.};
    double ye_min_temperature=7e9;
    StepThreshold mass_change{.005,-1.},mass_loss_rate_change,sound_crossing,cell_collapse;
    StepThreshold maximum_temperature,maximum_temperature_high,nuclear_power_high_T;
    double maximum_temperature_min_log=9.,maximum_temperature_high_min_log=-1.;
    double max_lgT_for_lgL_nuc_limit=1e99,delta_lgL_nuc_at_high_T_limit_lgT_min=1e99;
    double near_zams_nuclear_ratio=.9;
    bool maximum_temperature_after_zams=false,central_temperature_after_zams=true;
    double mass_loss_atol=1e-3,mass_loss_rtol=.5;
    StepThreshold total_energy_error,total_energy_error_rate;
    StepThreshold newton_step_limits[3]={{7.,-1.},{14.,-1.},{18.,-1.}};
    int retry_hold_steps=1;
    bool use_dt_low_pass_controller=true, include_luminosity_in_varcontrol=false;
    double min_timestep_factor=.8,timestep_dt_factor=.9,timestep_factor_for_retries=.5;
    double max_timestep_factor_at_high_T=1.1,min_logT_for_max_timestep_factor_at_high_T=1e99;
    double nuclear_depletion_high_t=-1.,nuclear_depletion_min_years=1e-9;
    double nuclear_depletion_min_abundance=1e-4;
    int nuclear_depletion_max_mass_number=52;
    bool okay_to_reduce_gradt_excess=true;
    double gradt_excess_f1=1e-5;
    double gradt_excess_f2=1e-3;
    double gradt_excess_age_fraction=.999;
    double gradt_excess_max_change=-1;
    double gradt_excess_lambda1=1.;
    double gradt_excess_beta1=.35;
    double gradt_excess_lambda2=.5;
    double gradt_excess_beta2=.25;
    double gradt_excess_dlambda=.1;
    double gradt_excess_dbeta=.1;
    double gradt_excess_max_center_h1=1.;
    double gradt_excess_min_center_he4=0.;
    double gradt_excess_max_logt=8.;
    double gradt_excess_min_mass=12.;
    double gradt_excess_min_log_tau_full_on=-99.;
    double gradt_excess_max_log_tau_full_off=-99.;
    bool use_gold_tolerances=true, convergence_ignore_equL_residuals=true;
    int hydro_mode=1;
    bool new_u_flag=false;
    bool rgb_gravity_quadrature=false;
    bool adaptive_im_cheb=false, adaptive_rgb=false, convective_memory=true; // Beta2C family only; runtime-only control
    bool adaptive_he_flash_newton=false; // strong He-flash recovery and local error audit
    int steps_before_use_gold2_tolerances=-1;
    bool use_gold2_tolerances=true; // runtime policy, not stored in EXMODEL1
    bool flash_quasistatic_rescue=false; // automatic quiet-flash static continuation after failed hydro solve
    int trust_region_mode=1, trust_region_trials=6, retry_auxiliary_budget=12;
    bool retry_profile=false;
    double trust_region_initial=1., trust_region_max=100.;
    bool flash_topology_audit=false;
    double flash_power_rise=.025, flash_power_fall=.025;
    bool adaptive_retry_continuation=false; // bounded retries with original residual audits
    bool normal_flash_stabilization=false; // runtime-only, per-step Gold2 selection
    bool ultra_flash_stabilization=false; // runtime policy; automatically gated, not stored in EXMODEL1
};
struct Config {double mass=1,z=.018,rotation=0,alpha=1.5,central_temperature=2e5,mesh_delta_coeff=preset::mesh_delta_coeff; double min_dt=1e-99,max_dt=0,step_safety=1.1,max_growth=1.2; std::function<bool()> cancelled; int threads=0; double initial_helium=-1; int timestep_policy=3; MeshControls mesh; MixingControls mix; SolverControls solver; std::optional<CustomStar> custom_star; std::string load_model,save_model,checkpoint_pack; int checkpoint_opacity=0; bool collect_full_kipp=true; double varcontrol_target=preset::varcontrol_target, flash_heating_fraction=.2; std::string flash_models_directory; ConsoleSettings console; bool gravity_dependent_mlt=false; preset::WindControls winds; numerics::MassAdjustControls mass_adjust;};
Result inspect_model(const std::string& path);
Result run(double solar_masses,double duration_myr);
using Progress=std::function<void(Result)>;
Result run(Config config,double duration_myr,Progress progress={},std::ostream* kipp_file=nullptr,std::ostream* history_file=nullptr);
}
