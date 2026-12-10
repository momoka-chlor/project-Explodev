#include "star.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <locale>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <unordered_set>
namespace star {
namespace {
std::string lower(std::string s){for(char& c:s)if(c>='A'&&c<='Z')c=char(c-'A'+'a');return s;}
double numeric(const std::string& s){
    // Decimal/scientific notation, locale-independent. No hexadecimal or NaN/Inf.
    std::istringstream in(s); in.imbue(std::locale::classic()); double v=0;
    if(!(in>>std::noskipws>>v)||in.peek()!=std::char_traits<char>::eof()||!std::isfinite(v))
        throw std::invalid_argument("Invalid finite decimal number: "+s);
    return v;
}
}
double CustomStar::metallicity() const{return std::accumulate(fractions.begin()+3,fractions.end(),0.);}
Mix CustomStar::molar() const{Mix y{};for(int i=0;i<NISO;++i)y[i]=fractions[i]/A[i];return y;}
void validate_custom_star(const CustomStar& s){
    if(!(s.mass>=.07&&s.mass<=500))throw std::invalid_argument("mass must be 0.07..500 Msun");
    if(!(s.rotation>=0&&s.rotation<.95))throw std::invalid_argument("rotation must be 0 <= v/vcrit < 0.95");
    for(double x:s.fractions)if(!(x>=0&&x<=1))throw std::invalid_argument("Each isotope mass fraction must be in [0,1]");
    if(std::abs(std::accumulate(s.fractions.begin(),s.fractions.end(),0.)-1.)>1e-8)
        throw std::invalid_argument("Isotope mass fractions must sum to 1 (tolerance 1e-8)");
    if(s.metallicity()>.06+1e-12&&!s.approximate)
        throw std::invalid_argument("Z exceeds 0.06. Existing EOS/opacity tables are not calibrated for this mixture; use approx=1 only for an experimental run.");
}
CustomStar parse_custom_star(const std::string& command){
    if(command.size()>4096)throw std::invalid_argument("Command too long (maximum 4096 bytes)");
    std::istringstream in(command);in.imbue(std::locale::classic());
    std::string token;in>>token;
    if(lower(token)!="star")throw std::invalid_argument("Expected: star mass=... rotation=... isotope=... (type help)");
    CustomStar s;std::unordered_set<std::string> seen;bool isotope=false;
    while(in>>token){
        const auto pos=token.find('=');
        if(pos==0||pos==std::string::npos||pos+1==token.size())throw std::invalid_argument("Expected key=value: "+token);
        auto key=lower(token.substr(0,pos));auto val=token.substr(pos+1);
        if(key=="m")key="mass";if(key=="v/vcrit"||key=="rot")key="rotation";if(key=="inert")key="fe56";
        if(!seen.insert(key).second)throw std::invalid_argument("Duplicate key: "+key);
        if(key=="mass")s.mass=numeric(val);
        else if(key=="rotation")s.rotation=numeric(val);
        else if(key=="approx"){
            if(val!="0"&&val!="1")throw std::invalid_argument("approx must be 0 or 1");s.approximate=val=="1";
        }else{
            auto it=std::find(isotope_names.begin(),isotope_names.end(),key);
            if(it==isotope_names.end())throw std::invalid_argument("Unknown isotope or key: "+key);
            s.fractions[std::distance(isotope_names.begin(),it)]=numeric(val);isotope=true;
        }
    }
    if(!seen.count("mass")||!seen.count("rotation")||!isotope)
        throw std::invalid_argument("mass, rotation and at least one isotope are required");
    validate_custom_star(s);
    // Only correct floating-point roundoff after explicit sum validation.
    const double sum=std::accumulate(s.fractions.begin(),s.fractions.end(),0.);
    for(double& x:s.fractions)x/=sum;
    validate_custom_star(s);
    return s;
}
std::string custom_star_help(){
    return "Explodev v1.0 RC1A | Initial composition\n"
      "star mass=<Msun> rotation=<v/vcrit> isotope=<mass fraction> ... [approx=1]\n"
      "help: this help | show: active command | clear: restore ordinary configuration\n"
      "Apply a star command, then press Start in the main configuration.\n"
      "Examples:\n  star mass=0.38 rotation=0 he4=1\n"
      "  star mass=1 rotation=0.2 h1=0.7 he4=0.28 c12=0.01 o16=0.01\n"
      "  star mass=0.6 rotation=0 c12=0.5 o16=0.5 approx=1\n"
      "Available isotopes: H1 He3 He4 C12 N14 O16 Ne20 Mg24 Si28 Fe56 (inert reservoir, not an iron-burning network).\n"
      "Case insensitive; aliases: m, rot, v/vcrit, inert. Use spaces between key=value pairs.\n"
      "All fractions are mass fractions 0..1; unspecified isotopes are zero. Sum must be 1 (1e-8 tolerance).\n"
      "Mass: 0.07..500 Msun; rotation: 0 <= v/vcrit < 0.95.\n"
      "X=H1; Y=He3+He4; Z=sum of C12 through Fe56.\n"
      "Existing EOS/opacity tables use X and Z with reference metal mixtures, not arbitrary isotope mixtures.\n"
      "Z>0.06 requires approx=1; out-of-grid tables use boundary values, not a new high-Z EOS/opacity.\n"
      "Even Z<=0.06 custom mixtures have approximate table physics. Highly enriched models may fail PMS initialization or evolution.\n"
      "Initial composition is homogeneous; this does not create a pre-built white dwarf or layered model.\n"
      "The command is not a system shell. Other advanced settings and target age are unchanged.\n";
}
std::string describe_custom_star(const CustomStar& s){
    validate_custom_star(s);std::ostringstream out;out.imbue(std::locale::classic());out<<std::setprecision(15);
    out<<"mass = "<<s.mass<<" Msun\nrotation = "<<s.rotation<<" v/vcrit\nX = "<<s.fractions[0]<<"\nY = "<<s.fractions[1]+s.fractions[2]<<"\nZ = "<<s.metallicity()<<'\n';
    for(int i=0;i<NISO;++i)out<<isotope_names[i]<<" = "<<s.fractions[i]<<'\n';
    out<<"approx = "<<s.approximate<<"\nWARNING: reference-mixture EOS/opacity; custom composition is experimental.\n";
    if(s.metallicity()>.06+1e-12)out<<"WARNING: Z > 0.06; table boundaries may be used. Not quantitatively validated.\n";
    return out.str();
}

namespace {
struct Control {const char* key; double lo,hi,def; const char* note; bool integral=false;};
constexpr Control controls[]={
 {"f",-1,1,-1,"overshoot e-folding; -1=clamp(0.001*M,0.012,0.035); 0 disables"},
 {"f0",-1,1,-1,"overshoot reference displacement; -1=clamp(0.0002*M,0.0024,0.007)"},
 {"rotational_mixing_scheme",0,1,1,"0=legacy; 1=thermally limited ES and chemical barrier protection",true},
 {"am_d_mix_factor",0,1,0.005,"chemical rotation diffusion multiplier"},
 {"am_nu_visc_factor",0,10,0.3,"angular momentum viscosity multiplier"},
 {"rotation_mu_barrier_factor",0,100,1,"positive composition buoyancy factor"},
 {"rotation_es_thermal_limit_factor",0,100,1,"local thermal circulation diffusivity limit"},
 {"d_dsi_factor",0,100,1,"DSI rotational diffusion multiplier; 0 disables"},
 {"d_sh_factor",0,100,1,"SH rotational diffusion multiplier; 0 disables"},
 {"d_ssi_factor",0,100,1,"SSI rotational diffusion multiplier; 0 disables"},
 {"d_es_factor",0,100,1,"ES rotational diffusion multiplier; 0 disables"},
 {"d_gsf_factor",0,100,1,"GSF rotational diffusion multiplier; 0 disables"},
 {"d_st_factor",0,100,1,"ST rotational diffusion multiplier; 0 disables"},
 {"smooth_d_st",0,101,5,"rotational smoothing width; 0 or 1 disables",true},
 {"smooth_nu_st",0,101,5,"rotational smoothing width; 0 or 1 disables",true},
 {"smooth_d_omega",0,101,5,"rotational smoothing width; 0 or 1 disables",true},
 {"smooth_am_nu_rot",0,101,5,"rotational smoothing width; 0 or 1 disables",true},

 {"static_mlt_face_chemical_override",0,1,1,"0=cell-min chemical D with unchanged static MLT heat transport; 1=face override (TDC unchanged)",true},
 {"mlt_implementation",0,1,1,"0=Beta2C Cox, guarded topology and chemical mixing; 1=coupled mixing family",true},
 {"convective_memory",0,1,1,"Beta2C hot nondegenerate interior convective decay memory; 0 disables",true},
 {"ms_gradient_protection",0,1,1,"core-H-burning abundance mesh protection; off before H burning and after core exhaustion",true},
 {"ms_mesh_dx_target",.001,.05,.003,"unsmoothed H/He abundance monitor target during core H burning"},
 {"ms_mesh_merge_dx",.001,.1,.004,"maximum H/He jump for merging during core H burning"},
 {"okay_to_reduce_gradt_excess",0,1,1,"Enable MLT++ gradient reduction",true},
 {"gradt_excess_f1",0,10,1e-5,"Minimum superadiabatic excess for reduction"},
 {"gradt_excess_f2",0,1,1e-3,"Remaining excess fraction at full boost"},
 {"gradt_excess_age_fraction",0,1,.999,"Previous boost weight in evolution clock"},
 {"gradt_excess_max_change",-1,1,-1,"Maximum boost change per step; negative disables"},
 {"gradt_excess_lambda1",-1,1,1.,"Upper Eddington-ratio anchor; negative forces full boost"},
 {"gradt_excess_beta1",0,1,.35,"Gas-pressure fraction at upper anchor"},
 {"gradt_excess_lambda2",0,1,.5,"Lower Eddington-ratio anchor"},
 {"gradt_excess_beta2",0,1,.25,"Gas-pressure fraction at lower anchor"},
 {"gradt_excess_dlambda",1e-08,1,.1,"Eddington-ratio transition width"},
 {"gradt_excess_dbeta",1e-08,1,.1,"Gas-pressure fraction transition width"},
 {"gradt_excess_max_center_h1",0,1,1.,"Disable boost above central H1 fraction"},
 {"gradt_excess_min_center_he4",0,1,0.,"Disable boost below central He4 fraction"},
 {"gradt_excess_max_logt",0,12,8.,"Maximum local log10 temperature for boost"},
 {"gradt_excess_min_mass",0,500,12.,"Minimum initial mass for boost in solar masses"},
 {"gradt_excess_min_log_tau_full_on",-99,99,-99.,"Log optical depth above which full local boost applies"},
 {"gradt_excess_max_log_tau_full_off",-99,99,-99.,"Log optical depth below which local boost is off"},
 {"ms_boost_reference_varcontrol",-1,1,.03,"MS-only structural-progress MLT++ clock; <=0 preserves original"},
 {"hg_convective_growth_soft",-1,1,.02,"soft maximum growth of H-rich envelope convective mass fraction; <=0 disables"},
 {"hg_convective_teff_soft",-1,1,.003,"soft redward log10 Teff change during envelope formation; <=0 disables"},
 {"hg_convective_teff_hard",-1,1,.009,"hard redward log10 Teff change during envelope formation; <=0 disables"},
 {"low_t_rgb_wind",0,preset::wind_scheme_count-1,0,"named wind prescription or numeric identifier"},
 {"low_t_rgb_wind.scaling_factor",0,1000,1,"direct multiplier for the selected mass loss"},
 {"low_t_rgb_wind.eta_factor",0,100,1,"intrinsic efficiency for Reimers or Blocker"},
 {"low_t_agb_wind",0,preset::wind_scheme_count-1,0,"named wind prescription or numeric identifier"},
 {"low_t_agb_wind.scaling_factor",0,1000,1,"direct multiplier for the selected mass loss"},
 {"low_t_agb_wind.eta_factor",0,100,1,"intrinsic efficiency for Reimers or Blocker"},
 {"high_t_lowhsurf_wind",0,preset::wind_scheme_count-1,0,"named wind prescription or numeric identifier"},
 {"high_t_lowhsurf_wind.scaling_factor",0,1000,1,"direct multiplier for the selected mass loss"},
 {"high_t_lowhsurf_wind.eta_factor",0,100,1,"intrinsic efficiency for Reimers or Blocker"},
 {"high_t_highhsurf_wind",0,preset::wind_scheme_count-1,0,"named wind prescription or numeric identifier"},
 {"high_t_highhsurf_wind.scaling_factor",0,1000,1,"direct multiplier for the selected mass loss"},
 {"high_t_highhsurf_wind.eta_factor",0,100,1,"intrinsic efficiency for Reimers or Blocker"},
 {"wind_hot_start",1000,100000,8000,"start of hot transition in K"},
 {"wind_hot_end",1000,100000,12000,"end of hot transition in K"},
 {"wind_poor_h",0,1,.35,"start of H-rich transition in surface H mass fraction"},
 {"wind_rich_h",0,1,.45,"end of H-rich transition in surface H mass fraction"},
 {"wind_fe_ratio",-1,100,-1,"iron-group abundance relative to solar; -1 uses scaled initial metals"},
 {"wind_rotation_days",0,1e8,0,"CS11 rotation period in days; 0 uses model surface rotation"},
 {"retry_profile",0,1,0,"emit retry phase timing and worker statistics"},
 {"trust_region_mode",0,2,1,"0=line search, 1=automatic dogleg recovery, 2=dogleg throughout coupled Newton"},
 {"trust_region_trials",1,16,6,"maximum radius trials per Newton iteration"},
 {"trust_region_initial",1e-8,1e4,1,"initial dimensionless scaled dogleg radius"},
 {"trust_region_max",1e-8,1e6,100,"maximum dimensionless scaled dogleg radius"},
 {"mesh_x_sensitivity",.1,10,1,"H/He gradient weight; all-isotope merge protection; higher=finer"},
 {"mesh_pgas_div_p_exponent",-1e99,1e99,0,"gas pressure fraction mesh exponent"},
 {"mesh_eps_sensitivity",0,4,1,"nuclear eps gradient refinement strength; 0 disables this extra monitor"},
 {"mesh_d_sensitivity",-1,10,-1,"optional log D monitor; nonpositive disables"},
 {"conv_boundary_sensitivity",.25,8,MeshControls::default_boundary_sensitivity,"multiply the boundary windows by this factor"},
 {"alpha_semiconvection",0,10,.1,"Langer semiconvective chemical mixing efficiency; 0 disables"},
 {"do_conv_premix",0,1,0,"conservative convective premixing (explicit on resume)"},
 {"convective_neutrality",0,1,0,"experimental predictive neutral-boundary diffusion; mutually exclusive with CPM",true},
 {"neutrality_region",0,3,1,"0=all, 1=central core, 2=detached shells, 3=surface envelope",true},
 {"neutrality_max_cells",1,128,16,"maximum predicted boundary cells per evolutionary step",true},
 {"neutrality_tolerance",0,.1,1e-4,"relative positive radiative-minus-adiabatic margin on virtual mixed side"},
 {"remove_mixing_singletons",0,1,1,"mixing and convective boundary control"},
 {"min_convective_gap",-1,10,-1,"mixing and convective boundary control"},
 {"min_semiconvection_gap",-1,10,-1,"mixing and convective boundary control"},
 {"min_thermohaline_gap",-1,10,-1,"mixing and convective boundary control"},
 {"min_thermohaline_dropout",-1,10,-1,"mixing and convective boundary control"},
 {"steps_before_use_gold2_tolerances",-1,100000,-1,"mixing and convective boundary control"},
 {"xtra_coef_b_l_nb_czb",0.001,1,1,"mixing and convective boundary control"},
 {"xtra_dist_b_l_nb_czb",0,10,0.2,"mixing and convective boundary control"},
 {"xtra_coef_a_l_nb_czb",0.001,1,1,"mixing and convective boundary control"},
 {"xtra_dist_a_l_nb_czb",0,10,0.2,"mixing and convective boundary control"},
 {"xtra_coef_b_u_nb_czb",0.001,1,1,"mixing and convective boundary control"},
 {"xtra_dist_b_u_nb_czb",0,10,0.2,"mixing and convective boundary control"},
 {"xtra_coef_a_u_nb_czb",0.001,1,1,"mixing and convective boundary control"},
 {"xtra_dist_a_u_nb_czb",0,10,0.2,"mixing and convective boundary control"},
 {"xtra_coef_b_l_hb_czb",0.001,1,1,"mixing and convective boundary control"},
 {"xtra_dist_b_l_hb_czb",0,10,0.2,"mixing and convective boundary control"},
 {"xtra_coef_a_l_hb_czb",0.001,1,1,"mixing and convective boundary control"},
 {"xtra_dist_a_l_hb_czb",0,10,0.2,"mixing and convective boundary control"},
 {"xtra_coef_b_u_hb_czb",0.001,1,1,"mixing and convective boundary control"},
 {"xtra_dist_b_u_hb_czb",0,10,0.2,"mixing and convective boundary control"},
 {"xtra_coef_a_u_hb_czb",0.001,1,1,"mixing and convective boundary control"},
 {"xtra_dist_a_u_hb_czb",0,10,0.2,"mixing and convective boundary control"},
 {"xtra_coef_b_l_heb_czb",0.001,1,1,"mixing and convective boundary control"},
 {"xtra_dist_b_l_heb_czb",0,10,0.2,"mixing and convective boundary control"},
 {"xtra_coef_a_l_heb_czb",0.001,1,1,"mixing and convective boundary control"},
 {"xtra_dist_a_l_heb_czb",0,10,0.2,"mixing and convective boundary control"},
 {"xtra_coef_b_u_heb_czb",0.001,1,1,"mixing and convective boundary control"},
 {"xtra_dist_b_u_heb_czb",0,10,0.2,"mixing and convective boundary control"},
 {"xtra_coef_a_u_heb_czb",0.001,1,1,"mixing and convective boundary control"},
 {"xtra_dist_a_u_heb_czb",0,10,0.2,"mixing and convective boundary control"},
 {"xtra_coef_b_l_zb_czb",0.001,1,1,"mixing and convective boundary control"},
 {"xtra_dist_b_l_zb_czb",0,10,0.2,"mixing and convective boundary control"},
 {"xtra_coef_a_l_zb_czb",0.001,1,1,"mixing and convective boundary control"},
 {"xtra_dist_a_l_zb_czb",0,10,0.2,"mixing and convective boundary control"},
 {"xtra_coef_b_u_zb_czb",0.001,1,1,"mixing and convective boundary control"},
 {"xtra_dist_b_u_zb_czb",0,10,0.2,"mixing and convective boundary control"},
 {"xtra_coef_a_u_zb_czb",0.001,1,1,"mixing and convective boundary control"},
 {"xtra_dist_a_u_zb_czb",0,10,0.2,"mixing and convective boundary control"},
 {"steps_before_use_tdc",-1,1000000000,-1,"-1: static MLT; >=0: enable experimental TDC after model number"},
 {"tdc_include_eturb_in_energy_equation",0,1,0,"native port control",true},
 {"tdc_alpha_c",-1e+99,1e+99,1,"native port control"},
 {"tdc_alpha_s",-1e+99,1e+99,1,"native port control"},
 {"tdc_alpha_d",-1e+99,1e+99,1,"native port control"},
 {"tdc_alpha_r",-1e+99,1e+99,0,"native port control"},
 {"delta_lgt_max_limit",-1e99,1e99,-1,"ordered timestep"},
 {"delta_lgt_max_hard_limit",-1e99,1e99,-1,"ordered timestep"},
 {"delta_lgt_max_limit_lgt_min",-1e99,1e99,9,"ordered timestep"},
 {"delta_lgt_max_at_high_t_limit",-1e99,1e99,-1,"ordered timestep"},
 {"delta_lgt_max_at_high_t_hard_limit",-1e99,1e99,-1,"ordered timestep"},
 {"delta_lgt_max_at_high_t_limit_lgt_min",-1e99,1e99,-1,"ordered timestep"},
 {"delta_lgl_nuc_at_high_t_limit",-1e99,1e99,-1,"ordered timestep"},
 {"delta_lgl_nuc_at_high_t_hard_limit",-1e99,1e99,-1,"ordered timestep"},
 {"delta_lgl_nuc_at_high_t_limit_lgt_min",-1e99,1e99,1e+99,"ordered timestep"},
 {"max_lgt_for_lgl_nuc_limit",-1e99,1e99,1e+99,"ordered timestep"},
 {"dt_div_dt_cell_collapse_limit",-1e99,1e99,-1,"ordered timestep"},
 {"dt_div_dt_cell_collapse_hard_limit",-1e99,1e99,-1,"ordered timestep"},
 {"lnuc_div_l_zams_limit",-1e99,1e99,0.9,"ordered timestep"},
 {"delta_lgt_max_limit_only_after_near_zams",0,1,0,"ordered timestep",true},
 {"delta_lgt_cntr_limit_only_after_near_zams",0,1,1,"ordered timestep",true},
 {"tdc_alpha_m",0,1e99,0,"Interior u-form TDC eddy viscosity; other forms pending"},
 {"tdc_alpha_m_use_explicit_mlt_vc_in_momentum_equation",0,1,0,"TDC explicit convective velocity for stress"},
 {"mlt_pturb_factor",0,1e99,0,"MLT turbulent pressure factor"},
 {"tdc_alpha_pt",-1e+99,1e+99,0,"native port control"},
 {"use_tdc_enthalpy_flux_limiter",0,1,0,"native port control",true},
 {"delta_dx_div_x_cntr_min",-1e+99,1e+99,-5,"native port control"},
 {"delta_dx_div_x_cntr_max",-1e+99,1e+99,0,"native port control"},
 {"delta_dx_div_x_cntr_limit",-1e+99,1e+99,0.1,"native port control"},
 {"delta_dx_div_x_cntr_hard_limit",-1e+99,1e+99,-1,"native port control"},
 {"delta_dx_div_x_drop_only",0,1,0,"native port control",true},
 {"max_timestep_factor_at_high_t",-1e+99,1e+99,1.1,"native port control"},
 {"min_logt_for_max_timestep_factor_at_high_t",-1e+99,1e+99,1e+99,"native port control"},
 {"delta_lg_xne_cntr_limit",-1e+99,1e+99,1e+99,"native port control"},
 {"delta_lg_xne_cntr_hard_limit",-1e+99,1e+99,-1,"native port control"},
 {"delta_lg_xne_cntr_min",-1e+99,1e+99,-5,"native port control"},
 {"delta_lg_xne_cntr_max",-1e+99,1e+99,0,"native port control"},
 {"delta_lg_xne_drop_only",0,1,0,"native port control",true},
 {"delta_lg_xsi_cntr_limit",-1e+99,1e+99,1e+99,"native port control"},
 {"delta_lg_xsi_cntr_hard_limit",-1e+99,1e+99,-1,"native port control"},
 {"delta_lg_xsi_cntr_min",-1e+99,1e+99,-5,"native port control"},
 {"delta_lg_xsi_cntr_max",-1e+99,1e+99,0,"native port control"},
 {"delta_lg_xsi_drop_only",0,1,0,"native port control",true},
 {"v_drag_factor",-1e99,1e99,0.0,"u momentum drag control"},
 {"v_drag",-1e99,1e99,0.0,"u momentum drag control"},
 {"q_for_v_drag_full_off",-1e99,1e99,0.95,"u momentum drag control"},
 {"q_for_v_drag_full_on",-1e99,1e99,0.96,"u momentum drag control"},
 {"tol_correction_norm",-1e99,1e99,3e-5,"recovered runtime control"},
 {"tol_max_correction",-1e99,1e99,3e-3,"recovered runtime control"},
 {"tol_correction_high_t_limit",-1e99,1e99,1e9,"recovered runtime control"},
 {"tol_correction_norm_high_t",-1e99,1e99,3e-3,"recovered runtime control"},
 {"tol_max_correction_high_t",-1e99,1e99,.3,"recovered runtime control"},
 {"tol_correction_extreme_t_limit",-1e99,1e99,6e9,"recovered runtime control"},
 {"tol_correction_norm_extreme_t",-1e99,1e99,8e-3,"recovered runtime control"},
 {"tol_max_correction_extreme_t",-1e99,1e99,.8,"recovered runtime control"},
 {"corr_coeff_limit",-1e99,1e99,.01,"recovered runtime control"},
 {"scale_correction_norm",-1e99,1e99,.1,"recovered runtime control"},
 {"scale_max_correction",-1e99,1e99,1e99,"recovered runtime control"},
 {"solver_itermin",-1,1000000000,2,"recovered runtime control",true},
 {"solver_itermin_until_reduce_min_corr_coeff",-1,1000000000,8,"recovered runtime control",true},
 {"solver_reduced_min_corr_coeff",-1e99,1e99,.1,"recovered runtime control"},
 {"ignore_min_corr_coeff_for_scale_max_correction",0,1,0,"recovered runtime control",true},
 {"do_solver_damping_for_neg_xa",0,1,1,"recovered runtime control",true},
 {"min_xa_hard_limit",-1e99,1e99,-1e-5,"recovered runtime control"},
 {"min_xa_hard_limit_for_hight",-1e99,1e99,-3e-5,"recovered runtime control"},
 {"logt_max_for_min_xa_hard_limit",-1e99,1e99,9.49,"recovered runtime control"},
 {"logt_min_for_min_xa_hard_limit_for_hight",-1e99,1e99,9.51,"recovered runtime control"},
 {"solver_max_tries_before_reject",-1,1000000000,25,"recovered runtime control",true},
 {"max_tries1",-1,1000000000,250,"recovered runtime control",true},
 {"max_tries_for_retry",-1,1000000000,25,"recovered runtime control",true},
 {"max_tries_after_5_retries",-1,1000000000,35,"recovered runtime control",true},
 {"max_tries_after_10_retries",-1,1000000000,50,"recovered runtime control",true},
 {"max_tries_after_20_retries",-1,1000000000,75,"recovered runtime control",true},
 {"sum_xa_hard_limit",-1e99,1e99,5e-4,"recovered runtime control"},
 {"sum_xa_hard_limit_for_hight",-1e99,1e99,1e-3,"recovered runtime control"},
 {"logt_max_for_sum_xa_hard_limit",-1e99,1e99,9.40,"recovered runtime control"},
 {"logt_min_for_sum_xa_hard_limit_for_hight",-1e99,1e99,9.44,"recovered runtime control"},
 {"xa_clip_limit",-1e99,1e99,1e-99,"recovered runtime control"},
 {"min_chem_eqn_scale",-1e99,1e99,1.,"recovered runtime control"},
 {"dedt_eqn_r_scale",-1e99,1e99,1e8,"recovered runtime control"},
 {"xa_scale",-1e99,1e99,1e-5,"recovered runtime control"},
 {"hydro_mtx_max_allowed_abs_dlogt",-1e99,1e99,99.,"recovered runtime control"},
 {"hydro_mtx_max_allowed_abs_dlogrho",-1e99,1e99,99.,"recovered runtime control"},
 {"min_logt_for_hydro_mtx_max_allowed",-1e99,1e99,-1e99,"recovered runtime control"},
 {"hydro_mtx_max_allowed_logt",-1e99,1e99,12.,"recovered runtime control"},
 {"hydro_mtx_max_allowed_logrho",-1e99,1e99,12.,"recovered runtime control"},
 {"hydro_mtx_min_allowed_logt",-1e99,1e99,1.,"recovered runtime control"},
 {"hydro_mtx_min_allowed_logrho",-1e99,1e99,-100.,"recovered runtime control"},
 {"use_gradt_actual_vs_gradt_mlt_for_t_gradient_eqn",0,1,0,"recovered runtime control",true},
 {"use_dprad_dm_form_of_t_gradient_eqn",0,1,0,"recovered runtime control",true},
 {"use_flux_limiting_with_dprad_dm_form",0,1,0,"recovered runtime control",true},
 {"min_kap_for_dprad_dm_eqn",-1e99,1e99,1e-4,"recovered runtime control"},
 {"max_logt_for_mlt",-1e99,1e99,99.,"recovered runtime control"},
 {"steps_before_use_velocity_time_centering",-1,1000000000,-1,"recovered runtime control",true},
 {"include_p_in_velocity_time_centering",0,1,0,"recovered runtime control",true},
 {"p_theta_for_velocity_time_centering",-1e99,1e99,.5,"recovered runtime control"},
 {"max_logt_for_include_p_and_l_in_velocity_time_centering",-1e99,1e99,1e99,"recovered runtime control"},
 {"use_rsp_form_of_scale_height",0,1,0,"recovered runtime control",true},
 {"alt_scale_height_flag",0,1,1,"recovered runtime control",true},
 {"max_logt_for_k_below_const_q",-1e99,1e99,5.,"recovered runtime control"},
 {"min_q_for_k_below_const_q",-1e99,1e99,.999,"recovered runtime control"},
 {"max_logt_for_k_const_mass",-1e99,1e99,6.,"recovered runtime control"},
 {"max_q_for_k_const_mass",-1e99,1e99,1.,"recovered runtime control"},
 {"min_q_for_k_const_mass",-1e99,1e99,.995,"recovered runtime control"},
 {"max_dq",-1e99,1e99,.01,"recovered runtime control"},
 {"min_dq_for_split",-1e99,1e99,1e-14,"recovered runtime control"},
 {"max_center_cell_dq",-1e99,1e99,1e-7,"recovered runtime control"},
 {"max_surface_cell_dq",-1e99,1e99,1e-12,"recovered runtime control"},
 {"mesh_max_allowed_ratio",-1e99,1e99,2.5,"recovered runtime control"},
 {"min_dq",-1e99,1e99,1e-14,"recovered runtime control"},
 {"min_dq_for_xa",-1e99,1e99,1e-14,"recovered runtime control"},
 {"min_dq_for_xa_convective",-1e99,1e99,1e-6,"recovered runtime control"},
 {"min_dq_for_logt",-1e99,1e99,1e-14,"recovered runtime control"},
 {"min_surface_cell_dq",-1e99,1e99,1e-99,"recovered runtime control"},
 {"mesh_min_dlnr",-1e99,1e99,1e-9,"recovered runtime control"},
 {"mesh_min_dr_div_cs",-1e99,1e99,-1.,"recovered runtime control"},
 {"mesh_min_dr_div_drstar",-1e99,1e99,-1.,"recovered runtime control"},
 {"max_num_subcells",-1,1000000000,2,"recovered runtime control",true},
 {"max_num_merge_cells",-1,1000000000,2,"recovered runtime control",true},
 {"max_num_merge_surface_cells",-1,1000000000,2,"recovered runtime control",true},
 {"mesh_min_k_old_for_split",-1,1000000000,0,"recovered runtime control",true},
 {"mesh_max_k_old_for_split",-1,1000000000,999999999,"recovered runtime control",true},
 {"mesh_ok_to_merge",0,1,1,"recovered runtime control",true},
 {"merge_if_dlnr_too_small",0,1,0,"recovered runtime control",true},
 {"merge_if_dr_div_cs_too_small",0,1,1,"recovered runtime control",true},
 {"merge_if_dr_div_drstar_too_small",0,1,1,"recovered runtime control",true},
 {"use_hydro_merge_limits_in_mesh_plan",0,1,0,"recovered runtime control",true},
 {"merge_amr_du_div_cs_limit_only_for_compression",0,1,0,"recovered runtime control",true},
 {"merge_amr_inhibit_at_jumps",0,1,0,"recovered runtime control",true},
 {"merge_amr_max_abs_du_div_cs",-1e99,1e99,.1,"recovered runtime control"},
 {"max_delta_x_for_merge",-1e99,1e99,0.1,"recovered runtime control"},
 {"use_gold_tolerances",0,1,1,"enable staged Gold residual tolerances"},
 {"use_gold2_tolerances",0,1,1,"enable tighter Gold2 residual tolerances"},
 {"convergence_ignore_equl_residuals",0,1,1,"exclude equL from selected residual statistics; retain independent energy checks"},
 {"min_dt",1e-99,1e-4,1e-99,"minimum retry timestep in years"},
 {"delta_lgl_h_limit",-1,10,-1,"nuclear luminosity limit"},
 {"delta_lgl_h_hard_limit",-1,10,-1,"nuclear luminosity hard limit"},
 {"lgl_h_drop_factor",.001,100,1,"nuclear luminosity drop factor"},
 {"delta_lgl_he_limit",-1,10,.025,"nuclear luminosity limit"},
 {"delta_lgl_he_hard_limit",-1,10,-1,"nuclear luminosity hard limit"},
 {"lgl_he_drop_factor",.001,100,1,"nuclear luminosity drop factor"},
 {"delta_lgl_z_limit",-1,10,-1,"nuclear luminosity limit"},
 {"delta_lgl_z_hard_limit",-1,10,-1,"nuclear luminosity hard limit"},
 {"lgl_z_drop_factor",.001,100,1,"nuclear luminosity drop factor"},
 {"varcontrol_dt_limit_ratio_hard_max",1,1e99,1e99,"timestep limit"},
 {"min_allowed_varcontrol_target",1e-99,1.,1e-10,"minimum permitted varcontrol_target"},
 {"time_delta_coeff",1e-99,1e99,1.,"multiplier for check_change and check_lgL thresholds"},
 {"delta_lg_xh_drop_only",0,1,0,"only limit central abundance decreases",true},
 {"delta_lg_xhe_drop_only",0,1,0,"only limit central abundance decreases",true},
 {"delta_lg_xc_drop_only",0,1,0,"only limit central abundance decreases",true},
 {"delta_lg_xo_drop_only",0,1,0,"only limit central abundance decreases",true},
 {"dx_nuc_drop_limit",-1,1,0.05,"timestep limit"},
 {"dx_nuc_drop_hard_limit",-1,1e99,1e99,"timestep limit"},
 {"rel_error_in_energy_limit",-1,1,-1,"timestep limit"},
 {"rel_error_in_energy_hard_limit",-1,1,-1,"timestep limit"},
 {"delta_lgt_limit",-1,20,0.5,"timestep limit"},
 {"delta_lgt_hard_limit",-1,20,-1,"timestep limit"},
 {"delta_lgt_limit_min_lgt",-99,1e99,1e99,"timestep limit"},
 {"delta_lgrho_limit",-1,20,1,"timestep limit"},
 {"delta_lgrho_hard_limit",-1,20,-1,"timestep limit"},
 {"delta_lgrho_limit_min_lgrho",-99,1e99,1e99,"timestep limit"},
 {"delta_lgp_limit",-1,20,1,"timestep limit"},
 {"delta_lgp_hard_limit",-1,20,-1,"timestep limit"},
 {"delta_lgp_limit_min_lgp",-99,1e99,1e99,"timestep limit"},
 {"delta_lge_limit",-1,20,0.1,"timestep limit"},
 {"delta_lge_hard_limit",-1,20,-1,"timestep limit"},
 {"delta_lge_limit_min_lge",-99,1e99,1e99,"timestep limit"},
 {"delta_lgr_limit",-1,20,0.5,"timestep limit"},
 {"delta_lgr_hard_limit",-1,20,-1,"timestep limit"},
 {"delta_lgr_limit_min_lgr",-99,1e99,1e99,"timestep limit"},
 {"delta_lgt_cntr_limit",-1,1e99,.01,"central change in dex"},
 {"delta_lgt_cntr_hard_limit",-1,1e99,-1,"central change in dex (retry)"},
 {"delta_lgrho_cntr_limit",-1,1e99,.05,"central change in dex"},
 {"delta_lgrho_cntr_hard_limit",-1,1e99,-1,"central change in dex (retry)"},
 {"delta_lgp_cntr_limit",-1,1e99,-1,"central change in dex"},
 {"delta_lgp_cntr_hard_limit",-1,1e99,-1,"central change in dex (retry)"},
 {"delta_xh_cntr_limit",-1,1e99,.01,"central mass-fraction change"},
 {"delta_xh_cntr_hard_limit",-1,1e99,.05,"central mass-fraction change (retry)"},
 {"delta_xhe_cntr_limit",-1,1e99,.01,"central mass-fraction change"},
 {"delta_xhe_cntr_hard_limit",-1,1e99,.05,"central mass-fraction change (retry)"},
 {"delta_xc_cntr_limit",-1,1e99,.01,"central mass-fraction change"},
 {"delta_xc_cntr_hard_limit",-1,1e99,.05,"central mass-fraction change (retry)"},
 {"delta_xne_cntr_limit",-1,1e99,.01,"central mass-fraction change"},
 {"delta_xne_cntr_hard_limit",-1,1e99,.05,"central mass-fraction change (retry)"},
 {"delta_xo_cntr_limit",-1,1e99,.01,"central mass-fraction change"},
 {"delta_xo_cntr_hard_limit",-1,1e99,.05,"central mass-fraction change (retry)"},
 {"delta_xsi_cntr_limit",-1,1e99,.01,"central mass-fraction change"},
 {"delta_xsi_cntr_hard_limit",-1,1e99,.05,"central mass-fraction change (retry)"},
 {"delta_lg_xh_cntr_limit",-1,1e99,.05,"central mass-fraction change in dex"},
 {"delta_lg_xh_cntr_hard_limit",-1,1e99,-1,"central mass-fraction change in dex (retry)"},
 {"delta_lg_xh_cntr_min",-99,0,-6,"lower central log mass-fraction gate"},
 {"delta_lg_xh_cntr_max",-99,0,0,"upper central log mass-fraction gate"},
 {"delta_lg_xhe_cntr_limit",-1,1e99,.1,"central mass-fraction change in dex"},
 {"delta_lg_xhe_cntr_hard_limit",-1,1e99,-1,"central mass-fraction change in dex (retry)"},
 {"delta_lg_xhe_cntr_min",-99,0,-6,"lower central log mass-fraction gate"},
 {"delta_lg_xhe_cntr_max",-99,0,0,"upper central log mass-fraction gate"},
 {"delta_lg_xc_cntr_limit",-1,1e99,.1,"central mass-fraction change in dex"},
 {"delta_lg_xc_cntr_hard_limit",-1,1e99,-1,"central mass-fraction change in dex (retry)"},
 {"delta_lg_xc_cntr_min",-99,0,-5,"lower central log mass-fraction gate"},
 {"delta_lg_xc_cntr_max",-99,0,0,"upper central log mass-fraction gate"},
 {"delta_lg_xo_cntr_limit",-1,1e99,-1,"central mass-fraction change in dex"},
 {"delta_lg_xo_cntr_hard_limit",-1,1e99,-1,"central mass-fraction change in dex (retry)"},
 {"delta_lg_xo_cntr_min",-99,0,-5,"lower central log mass-fraction gate"},
 {"delta_lg_xo_cntr_max",-99,0,0,"upper central log mass-fraction gate"},
 {"dh_limit",-1,1e99,-1,"radiative-zone absolute mass-fraction change"},
 {"dh_hard_limit",-1,1e99,-1,"radiative-zone absolute mass-fraction change (retry)"},
 {"dh_limit_min_h",0,1e99,1e99,"minimum mass fraction for absolute check"},
 {"dh_div_h_limit",-1,1e99,.9,"radiative-zone relative mass-fraction change"},
 {"dh_div_h_hard_limit",-1,1e99,-1,"radiative-zone relative mass-fraction change (retry)"},
 {"dh_div_h_limit_min_h",0,1e99,.001,"minimum mass fraction for relative check"},
 {"dh_decreases_only",0,1,1,"limit only abundance decreases",true},
 {"dhe_limit",-1,1e99,-1,"radiative-zone absolute mass-fraction change"},
 {"dhe_hard_limit",-1,1e99,-1,"radiative-zone absolute mass-fraction change (retry)"},
 {"dhe_limit_min_he",0,1e99,1e99,"minimum mass fraction for absolute check"},
 {"dhe_div_he_limit",-1,1e99,.9,"radiative-zone relative mass-fraction change"},
 {"dhe_div_he_hard_limit",-1,1e99,-1,"radiative-zone relative mass-fraction change (retry)"},
 {"dhe_div_he_limit_min_he",0,1e99,.001,"minimum mass fraction for relative check"},
 {"dhe_decreases_only",0,1,1,"limit only abundance decreases",true},
 {"dhe3_limit",-1,1e99,-1,"radiative-zone absolute mass-fraction change"},
 {"dhe3_hard_limit",-1,1e99,-1,"radiative-zone absolute mass-fraction change (retry)"},
 {"dhe3_limit_min_he3",0,1e99,1e99,"minimum mass fraction for absolute check"},
 {"dhe3_div_he3_limit",-1,1e99,-1,"radiative-zone relative mass-fraction change"},
 {"dhe3_div_he3_hard_limit",-1,1e99,-1,"radiative-zone relative mass-fraction change (retry)"},
 {"dhe3_div_he3_limit_min_he3",0,1e99,1e99,"minimum mass fraction for relative check"},
 {"dhe3_decreases_only",0,1,1,"limit only abundance decreases",true},
 {"dx_limit",-1,1e99,-1,"radiative-zone absolute mass-fraction change"},
 {"dx_hard_limit",-1,1e99,-1,"radiative-zone absolute mass-fraction change (retry)"},
 {"dx_limit_min_x",0,1e99,1e99,"minimum mass fraction for absolute check"},
 {"dx_div_x_limit",-1,1e99,-1,"radiative-zone relative mass-fraction change"},
 {"dx_div_x_hard_limit",-1,1e99,-1,"radiative-zone relative mass-fraction change (retry)"},
 {"dx_div_x_limit_min_x",0,1e99,1e99,"minimum mass fraction for relative check"},
 {"dx_decreases_only",0,1,1,"limit only abundance decreases",true},
 {"dx_mix_dist_limit",0,150,1e-4,"exclusion distance from mixing boundaries in solar masses"},
 {"delta_lgl_limit",-1,1e99,.1,"surface luminosity change in dex"},
 {"delta_lgl_hard_limit",-1,1e99,-1,"surface luminosity change in dex (retry)"},
 {"delta_lgteff_limit",-1,1e99,.01,"effective-temperature change in dex"},
 {"delta_lgteff_hard_limit",-1,1e99,-1,"effective-temperature change in dex (retry)"},
 {"delta_hr_limit",-1,1e99,-1,"weighted HR displacement"},
 {"delta_hr_hard_limit",-1,1e99,-1,"weighted HR displacement (retry)"},
 {"dl_div_l_limit",-1,1e99,-1,"local fractional luminosity change"},
 {"dl_div_l_hard_limit",-1,1e99,-1,"local fractional luminosity change (retry)"},
 {"delta_log_eps_nuc_limit",-1,1e99,-1,"local nuclear heating increase in dex"},
 {"delta_log_eps_nuc_hard_limit",-1,1e99,-1,"local nuclear heating increase in dex (retry)"},
 {"delta_lgl_nuc_cat_limit",-1,1e99,-1,"log10 of local power-channel change in solar luminosities"},
 {"delta_lgl_nuc_cat_hard_limit",-1,1e99,-1,"log10 of local power-channel change in solar luminosities (retry)"},
 {"delta_ye_hight_limit",-1,1e99,99,"high-temperature composition electron-fraction change"},
 {"delta_ye_hight_hard_limit",-1,1e99,-1,"high-temperature composition electron-fraction change (retry)"},
 {"delta_lg_star_mass_limit",-1,1e99,.005,"total mass change in dex"},
 {"delta_lg_star_mass_hard_limit",-1,1e99,-1,"total mass change in dex (retry)"},
 {"delta_mdot_limit",-1,1e99,-1,"normalized wind-rate change"},
 {"delta_mdot_hard_limit",-1,1e99,-1,"normalized wind-rate change (retry)"},
 {"dt_div_min_dr_div_cs_limit",-1,1e99,-1,"hydrodynamic dt divided by minimum sound-crossing time"},
 {"dt_div_min_dr_div_cs_hard_limit",-1,1e99,-1,"hydrodynamic dt divided by minimum sound-crossing time (retry)"},
 {"delta_lgl_nuc_limit",-1,1e99,-1,"integrated net nuclear power change in dex"},
 {"delta_lgl_nuc_hard_limit",-1,1e99,-1,"integrated net nuclear power change in dex (retry)"},
 {"lgl_h_burn_min",-99,99,1.5,"minimum current log10 nuclear power in solar luminosities"},
 {"lgl_h_burn_relative_limit",0,99,3,"maximum log difference below competing nuclear channels"},
 {"lgl_he_burn_min",-99,99,2.5,"minimum current log10 nuclear power in solar luminosities"},
 {"lgl_he_burn_relative_limit",0,99,3,"maximum log difference below competing nuclear channels"},
 {"lgl_z_burn_min",-99,99,2.5,"minimum current log10 nuclear power in solar luminosities"},
 {"lgl_z_burn_relative_limit",0,99,3,"maximum log difference below competing nuclear channels"},
 {"lgl_nuc_burn_min",-99,99,.5,"minimum current log10 nuclear power in solar luminosities"},
 {"lgl_nuc_drop_factor",.001,100,1,"scale the power change limit during a decrease"},
 {"delta_lgl_limit_l_min",-100,1e99,-100,"minimum surface luminosity in solar units"},
 {"delta_hr_ds_l",0,1e99,1,"HR luminosity weight"},
 {"delta_hr_ds_teff",0,1e99,1,"HR effective-temperature weight"},
 {"dl_div_l_limit_min_l",0,1e99,1e99,"minimum local luminosity in solar units"},
 {"lgl_nuc_cat_burn_min",-99,99,-1,"minimum log10 channel power in solar units at both endpoints"},
 {"lgl_nuc_mix_dist_limit",0,1,1e-6,"boundary exclusion as a fraction of stellar mass"},
 {"mint_for_hight_ye_limit",0,1e99,7e9,"minimum temperature for Ye limit in kelvin"},
 {"delta_mdot_atol",0,1e99,1e-3,"absolute wind-rate scale in solar masses per year"},
 {"delta_mdot_rtol",0,1e99,.5,"relative wind-rate scale"},
 {"timestep_dt_factor",.001,1,.9,"excess-to-ratio base for nuclear luminosity"},
 {"new_u_flag",0,1,0,"select cell-centered Riemann u momentum for dynamic models"},
 {"timestep_factor_for_retries",.01,.99,.5,"retry step multiplier"},
 {"include_l_in_correction_limits",0,1,1,"sizeB luminosity correction"},
 {"ignore_species_in_max_correction",0,1,0,"sizeB exclude species from max"},
 {"min_timestep_factor",.001,1,.8,"minimum accepted-step dt proposal factor"},
 {"dx_nuc_drop_limit_at_high_t",-1,1,-1,"depletion limit above central log10 T = 9.45"},
 {"dx_nuc_drop_min_yrs_for_dt",0,1e99,1e-9,"minimum years for soft depletion limit"},
 {"dx_nuc_drop_min_x_limit",0,1,1e-4,"minimum current isotope mass fraction for depletion check"},
 {"check_delta_lgl_pp",0,1,1,"include power channel in local nuclear limiter",true},
 {"check_delta_lgl_cno",0,1,1,"include power channel in local nuclear limiter",true},
 {"check_delta_lgl_3alf",0,1,1,"include power channel in local nuclear limiter",true},
 {"check_delta_lgl_c12_alpha",0,1,1,"include power channel in local nuclear limiter",true},
 {"check_delta_lgl_o16_alpha",0,1,1,"include power channel in local nuclear limiter",true},
 {"check_delta_lgl_ne20_alpha",0,1,1,"include power channel in local nuclear limiter",true},
 {"check_delta_lgl_n14_alpha",0,1,1,"include power channel in local nuclear limiter",true},
 {"check_delta_lgl_mg24_alpha",0,1,1,"include power channel in local nuclear limiter",true},
 {"check_delta_lgl_cc",0,1,1,"include power channel in local nuclear limiter",true},
 {"check_delta_lgl_co",0,1,1,"include power channel in local nuclear limiter",true},
 {"check_delta_lgl_oo",0,1,1,"include power channel in local nuclear limiter",true},
 {"limit_for_rel_error_in_energy_conservation",-1,1e99,-1,"DEDT defect relative to total energy"},
 {"hard_limit_for_rel_error_in_energy_conservation",-1,1e99,-1,"DEDT defect relative to total energy (retry)"},
 {"limit_for_rel_rate_in_energy_conservation",-1,1e99,-1,"DEDT defect relative to total energy per second"},
 {"hard_limit_for_rel_rate_in_energy_conservation",-1,1e99,-1,"DEDT defect relative to total energy (retry) per second"},
 {"newton_iterations_limit",-1,1000,7,"soft Newton iteration count",true},
 {"newton_iterations_hard_limit",-1,1000,-1,"hard Newton iteration count",true},
 {"gold_newton_iterations_limit",-1,1000,14,"soft Newton iteration count",true},
 {"gold_newton_iterations_hard_limit",-1,1000,-1,"hard Newton iteration count",true},
 {"gold2_newton_iterations_limit",-1,1000,18,"soft Newton iteration count",true},
 {"gold2_newton_iterations_hard_limit",-1,1000,-1,"hard Newton iteration count",true},
 {"dx_nuc_drop_max_a_limit",0,56,52,"maximum isotope mass number for depletion limiter",true},
 {"retry_hold",0,1000,1,"accepted steps with no dt growth after retry",true},
 {"use_dt_low_pass_controller",0,1,1,"enable H211b",true},
 {"include_l_in_error_est",0,1,0,"include L in solar units in varcontrol",true},
 {"varcontrol_target",1e-10,.1,preset::varcontrol_target,"spatially filtered mean relative structure change"},
 {"mesh_delta_coeff",.1,10,preset::mesh_delta_coeff,"global mesh coefficient; smaller=finer (GUI unless overridden)"},
 {"mesh_p_weight",0,300,40,"log P monitor weight"},
 {"mesh_t_weight",0,500,110,"log T monitor weight"},
 {"mesh_e_weight",0,500,0,"optional mesh monitor"},
 {"mesh_t2_weight",0,500,0,"optional mesh monitor"},
 {"mesh_r_weight",0,500,0,"optional mesh monitor"},
 {"mesh_m_weight",0,500,0,"optional mesh monitor"},
 {"mesh_gradt_weight",0,500,0,"optional mesh monitor"},
 {"mesh_kap_weight",0,500,0,"optional mesh monitor"},
 {"mesh_tau_weight",0,500,0,"optional mesh monitor"},
 {"mesh_omega_weight",0,500,0,"optional mesh monitor"},
 {"mesh_he4_weight",0,300,30,"He4 monitor base weight"},
 {"mesh_max_zones",64,MeshControls::default_max_allowed_nz,MeshControls::default_max_allowed_nz,"mesh planner zone budget; integer, not an instantaneous trim"},
 {"mlt_gravity",0,1,0,"0=fixed alpha; 1=surface gravity dependent alpha (1.5 to 2.0)"},
 {"max_dt",0,5e13,0,"maximum physical dt in years; 0 selects automatic mass-dependent cap"},
 {"max_growth",1,10,1.2,"maximum dt growth (GUI unless overridden)"}
};
std::string trim(const std::string& s){auto a=s.find_first_not_of(" \t\r\n");if(a==std::string::npos)return {};return s.substr(a,s.find_last_not_of(" \t\r\n")-a+1);}
constexpr std::string_view wind_keys[]={"low_t_rgb_wind","low_t_agb_wind",
 "high_t_lowhsurf_wind","high_t_highhsurf_wind"};
int wind_slot(std::string_view key){
 const auto prefix=key.substr(0,key.find('.'));
 for(int i=0;i<4;++i)if(prefix==wind_keys[i])return i;
 return -1;
}
bool wind_selector(std::string_view key){
 return wind_slot(key)>=0&&key.find('.')==std::string_view::npos;
}
double control_value(const std::string& key,const std::string& token){
 if(wind_selector(key)){
  const auto name=lower(token);
  for(size_t i=0;i<preset::wind_scheme_count;++i)
   if(name==lower(preset::wind_names[i]))return double(i);
  if(name=="blöcker")return double(preset::WindScheme::blocker);
  if(name=="gräfener"||name=="graefener")return double(preset::WindScheme::grafener);
 }
 return numeric(token);
}
const Control& control(const std::string& key,double value){
 for(const auto& c:controls)if(key==c.key){
  const bool integral=c.integral||wind_selector(key)||key=="retry_profile"||key=="trust_region_mode"||
   key=="trust_region_trials"||key=="mlt_gravity"||key=="mesh_max_zones"||
   key=="steps_before_use_gold2_tolerances"||key=="remove_mixing_singletons"||
   key=="do_conv_premix"||key=="use_gold_tolerances"||key=="use_gold2_tolerances"||
   key=="convergence_ignore_equl_residuals";
  if(!(value>=c.lo&&value<=c.hi)||(key=="mesh_d_sensitivity"&&value<0&&value!=-1)||
    (key=="wind_fe_ratio"&&value<0&&value!=-1)||((key=="f"||key=="f0")&&value<0&&value!=-1)||(integral&&std::floor(value)!=value))
      throw std::invalid_argument("Out of range or invalid value for "+key);
  return c;
 }
 throw std::invalid_argument("Unknown control: "+key);
}
}
ConsoleSettings parse_console(const std::string& script, ConsoleSettings out){
 if(script.size()>8192)throw std::invalid_argument("Console script too long (8192 bytes); clear and re-enter active settings");
 std::string line,statement;std::istringstream lines(script);
 while(std::getline(lines,line)){
  std::istringstream commands(line);
  while(std::getline(commands,statement,';')){
   statement=trim(statement);if(statement.empty())continue;
   std::istringstream in(statement);std::string verb;in>>verb;verb=lower(verb);
   if(verb=="star"){out.star=parse_custom_star(statement);continue;}
   if(verb=="reset"){
    std::string key,extra;in>>key;key=lower(key);if(in>>extra)throw std::invalid_argument("Expected reset star|controls|all|<key>");
    if(key=="star")out.star.reset();else if(key=="controls")out.values.clear();else if(key=="all")out=ConsoleSettings{};
    else {if(key=="var_control"||key=="varcontrol")key="varcontrol_target";
    if(key=="covergence_ignore_equl_res"||key=="convergence_ignore_equl_res")key="convergence_ignore_equl_residuals";bool known=false;for(const auto& c:controls)known|=key==c.key;if(!known)throw std::invalid_argument("Unknown reset target: "+key);out.values.erase(key);}continue;
   }
   if(verb!="set")throw std::invalid_argument("Expected star, set, or reset (type help)");
   std::string token;std::unordered_set<std::string> seen;bool any=false;
   while(in>>token){auto pos=token.find('=');if(pos==0||pos==std::string::npos||pos+1==token.size())throw std::invalid_argument("Expected key=value: "+token);
    auto key=lower(token.substr(0,pos));if(key=="var_control"||key=="varcontrol")key="varcontrol_target";
    if(key=="covergence_ignore_equl_res"||key=="convergence_ignore_equl_res")key="convergence_ignore_equl_residuals";
    if(!seen.insert(key).second)throw std::invalid_argument("Duplicate control: "+key);
    double v=control_value(key,token.substr(pos+1));control(key,v);out.values[key]=v;any=true;
   }if(!any)throw std::invalid_argument("set needs at least one key=value");
  }
 }
 auto value=[&](const char* key,double fallback){auto it=out.values.find(key);return it==out.values.end()?fallback:it->second;};
 if(value("gradt_excess_lambda1",1.)>=0. && value("gradt_excess_lambda1",1.)<=value("gradt_excess_lambda2",.5))
    throw std::invalid_argument("Upper boost lambda must exceed lower lambda (or be negative)");
 if(value("gradt_excess_min_log_tau_full_on",-99.)<value("gradt_excess_max_log_tau_full_off",-99.))
    throw std::invalid_argument("Full-on optical depth must not be below full-off depth");
 return out;
}
std::string serialize_console(const ConsoleSettings& s){
 std::ostringstream o; o.imbue(std::locale::classic());
 o<<std::setprecision(std::numeric_limits<double>::max_digits10);
 if(s.star){
  const auto& star=*s.star; validate_custom_star(star);
  o<<"star mass="<<star.mass<<" rotation="<<star.rotation<<" approx="<<star.approximate;
  for(int i=0;i<NISO;++i)if(star.fractions[i]!=0.)o<<' '<<isotope_names[i]<<'='<<star.fractions[i];
 }
 for(const auto& [k,v]:s.values){
  control(k,v); if(o.tellp()>0)o<<"; "; o<<"set "<<k<<'='<<v;
 }
 const auto result=o.str();
 if(result.size()>8192)throw std::invalid_argument("Active console settings exceed 8192 bytes; reset unused controls");
 return result;
}
void apply_console(Config& c,const ConsoleSettings& s,bool resume){
 if(!resume&&s.star)c.custom_star=s.star;
 for(auto& [k,v]:s.values){control(k,v);
  const int slot=wind_slot(k);
  if(slot>=0){
   auto& wind=c.winds.slots[slot];
   if(wind_selector(k))wind.scheme=static_cast<preset::WindScheme>(int(v));
   else if(k.find(".scaling_factor")!=std::string::npos)wind.scaling_factor=v;
   else wind.eta_factor=v;
   continue;
  }
   if(k=="wind_hot_start"){ c.winds.hot_start=v; continue; }
   if(k=="wind_hot_end"){ c.winds.hot_end=v; continue; }
   if(k=="wind_poor_h"){ c.winds.poor_h=v; continue; }
   if(k=="wind_rich_h"){ c.winds.rich_h=v; continue; }
   if(k=="wind_fe_ratio"){ c.winds.fe_ratio=v; continue; }
   if(k=="wind_rotation_days"){ c.winds.rotation_days=v; continue; }
   if(k=="okay_to_reduce_gradt_excess"){ c.solver.okay_to_reduce_gradt_excess=v==1.; continue; }
   if(k=="gradt_excess_f1"){ c.solver.gradt_excess_f1=v; continue; }
   if(k=="gradt_excess_f2"){ c.solver.gradt_excess_f2=v; continue; }
   if(k=="gradt_excess_age_fraction"){ c.solver.gradt_excess_age_fraction=v; continue; }
   if(k=="gradt_excess_max_change"){ c.solver.gradt_excess_max_change=v; continue; }
   if(k=="gradt_excess_lambda1"){ c.solver.gradt_excess_lambda1=v; continue; }
   if(k=="gradt_excess_beta1"){ c.solver.gradt_excess_beta1=v; continue; }
   if(k=="gradt_excess_lambda2"){ c.solver.gradt_excess_lambda2=v; continue; }
   if(k=="gradt_excess_beta2"){ c.solver.gradt_excess_beta2=v; continue; }
   if(k=="gradt_excess_dlambda"){ c.solver.gradt_excess_dlambda=v; continue; }
   if(k=="gradt_excess_dbeta"){ c.solver.gradt_excess_dbeta=v; continue; }
   if(k=="gradt_excess_max_center_h1"){ c.solver.gradt_excess_max_center_h1=v; continue; }
   if(k=="gradt_excess_min_center_he4"){ c.solver.gradt_excess_min_center_he4=v; continue; }
   if(k=="gradt_excess_max_logt"){ c.solver.gradt_excess_max_logt=v; continue; }
   if(k=="gradt_excess_min_mass"){ c.solver.gradt_excess_min_mass=v; continue; }
   if(k=="gradt_excess_min_log_tau_full_on"){ c.solver.gradt_excess_min_log_tau_full_on=v; continue; }
   if(k=="gradt_excess_max_log_tau_full_off"){ c.solver.gradt_excess_max_log_tau_full_off=v; continue; }
   if(k=="retry_profile"){ c.solver.retry_profile=v==1.; continue; }
   if(k=="trust_region_mode"){ c.solver.trust_region_mode=int(v); continue; }
   if(k=="trust_region_trials"){ c.solver.trust_region_trials=int(v); continue; }
   if(k=="trust_region_initial"){ c.solver.trust_region_initial=v; continue; }
   if(k=="trust_region_max"){ c.solver.trust_region_max=v; continue; }
   if(k=="mesh_x_sensitivity"){ c.mesh.x_sensitivity=v; continue; }
   if(k=="mesh_pgas_div_p_exponent"){ c.mesh.mesh_Pgas_div_P_exponent=v; continue; }
   if(k=="mesh_eps_sensitivity"){ c.mesh.eps_sensitivity=v; continue; }
   if(k=="mesh_d_sensitivity"){ c.mesh.d_sensitivity=v; continue; }
   if(k=="conv_boundary_sensitivity"){ c.mesh.boundary_sensitivity=v; continue; }
   if(k=="f"){ c.mix.f=v; continue; }
   if(k=="f0"){ c.mix.f0=v; continue; }
   if(k=="rotational_mixing_scheme"){ c.mix.rotational_mixing_scheme=int(v); continue; }
   if(k=="am_d_mix_factor"){ c.mix.am_D_mix_factor=v; continue; }
   if(k=="am_nu_visc_factor"){ c.mix.am_nu_visc_factor=v; continue; }
   if(k=="rotation_mu_barrier_factor"){ c.mix.rotation_mu_barrier_factor=v; continue; }
   if(k=="rotation_es_thermal_limit_factor"){ c.mix.rotation_es_thermal_limit_factor=v; continue; }
   if(k=="d_dsi_factor"){ c.mix.D_DSI_factor=v; continue; }
   if(k=="d_sh_factor"){ c.mix.D_SH_factor=v; continue; }
   if(k=="d_ssi_factor"){ c.mix.D_SSI_factor=v; continue; }
   if(k=="d_es_factor"){ c.mix.D_ES_factor=v; continue; }
   if(k=="d_gsf_factor"){ c.mix.D_GSF_factor=v; continue; }
   if(k=="d_st_factor"){ c.mix.D_ST_factor=v; continue; }
   if(k=="smooth_d_st"){ c.mix.smooth_D_ST=int(v); continue; }
   if(k=="smooth_nu_st"){ c.mix.smooth_nu_ST=int(v); continue; }
   if(k=="smooth_d_omega"){ c.mix.smooth_D_omega=int(v); continue; }
   if(k=="smooth_am_nu_rot"){ c.mix.smooth_am_nu_rot=int(v); continue; }
   if(k=="alpha_semiconvection"){ c.mix.alpha_semiconvection=v; continue; }
   if(k=="do_conv_premix"){ c.mix.do_conv_premix=v==1.; continue; }
   if(k=="convective_neutrality"){ c.mix.convective_neutrality=v==1.; continue; }
   if(k=="neutrality_region"){ c.mix.neutrality_region=int(v); continue; }
   if(k=="neutrality_max_cells"){ c.mix.neutrality_max_cells=int(v); continue; }
   if(k=="neutrality_tolerance"){ c.mix.neutrality_tolerance=v; continue; }
   if(k=="remove_mixing_singletons"){ c.mix.remove_mixing_singletons=v==1.; continue; }
   if(k=="min_convective_gap"){ c.mix.min_convective_gap=v; continue; }
   if(k=="min_semiconvection_gap"){ c.mix.min_semiconvection_gap=v; continue; }
   if(k=="min_thermohaline_gap"){ c.mix.min_thermohaline_gap=v; continue; }
   if(k=="min_thermohaline_dropout"){ c.mix.min_thermohaline_dropout=v; continue; }
   if(k=="steps_before_use_gold2_tolerances"){ c.solver.steps_before_use_gold2_tolerances=int(v); continue; }
   if(k=="xtra_coef_b_l_nb_czb"){ c.mesh.conv_boundary[0][0].factor=v; continue; }
   if(k=="xtra_dist_b_l_nb_czb"){ c.mesh.conv_boundary[0][0].distance=v; continue; }
   if(k=="xtra_coef_a_l_nb_czb"){ c.mesh.conv_boundary[0][1].factor=v; continue; }
   if(k=="xtra_dist_a_l_nb_czb"){ c.mesh.conv_boundary[0][1].distance=v; continue; }
   if(k=="xtra_coef_b_u_nb_czb"){ c.mesh.conv_boundary[0][2].factor=v; continue; }
   if(k=="xtra_dist_b_u_nb_czb"){ c.mesh.conv_boundary[0][2].distance=v; continue; }
   if(k=="xtra_coef_a_u_nb_czb"){ c.mesh.conv_boundary[0][3].factor=v; continue; }
   if(k=="xtra_dist_a_u_nb_czb"){ c.mesh.conv_boundary[0][3].distance=v; continue; }
   if(k=="xtra_coef_b_l_hb_czb"){ c.mesh.conv_boundary[1][0].factor=v; continue; }
   if(k=="xtra_dist_b_l_hb_czb"){ c.mesh.conv_boundary[1][0].distance=v; continue; }
   if(k=="xtra_coef_a_l_hb_czb"){ c.mesh.conv_boundary[1][1].factor=v; continue; }
   if(k=="xtra_dist_a_l_hb_czb"){ c.mesh.conv_boundary[1][1].distance=v; continue; }
   if(k=="xtra_coef_b_u_hb_czb"){ c.mesh.conv_boundary[1][2].factor=v; continue; }
   if(k=="xtra_dist_b_u_hb_czb"){ c.mesh.conv_boundary[1][2].distance=v; continue; }
   if(k=="xtra_coef_a_u_hb_czb"){ c.mesh.conv_boundary[1][3].factor=v; continue; }
   if(k=="xtra_dist_a_u_hb_czb"){ c.mesh.conv_boundary[1][3].distance=v; continue; }
   if(k=="xtra_coef_b_l_heb_czb"){ c.mesh.conv_boundary[2][0].factor=v; continue; }
   if(k=="xtra_dist_b_l_heb_czb"){ c.mesh.conv_boundary[2][0].distance=v; continue; }
   if(k=="xtra_coef_a_l_heb_czb"){ c.mesh.conv_boundary[2][1].factor=v; continue; }
   if(k=="xtra_dist_a_l_heb_czb"){ c.mesh.conv_boundary[2][1].distance=v; continue; }
   if(k=="xtra_coef_b_u_heb_czb"){ c.mesh.conv_boundary[2][2].factor=v; continue; }
   if(k=="xtra_dist_b_u_heb_czb"){ c.mesh.conv_boundary[2][2].distance=v; continue; }
   if(k=="xtra_coef_a_u_heb_czb"){ c.mesh.conv_boundary[2][3].factor=v; continue; }
   if(k=="xtra_dist_a_u_heb_czb"){ c.mesh.conv_boundary[2][3].distance=v; continue; }
   if(k=="xtra_coef_b_l_zb_czb"){ c.mesh.conv_boundary[3][0].factor=v; continue; }
   if(k=="xtra_dist_b_l_zb_czb"){ c.mesh.conv_boundary[3][0].distance=v; continue; }
   if(k=="xtra_coef_a_l_zb_czb"){ c.mesh.conv_boundary[3][1].factor=v; continue; }
   if(k=="xtra_dist_a_l_zb_czb"){ c.mesh.conv_boundary[3][1].distance=v; continue; }
   if(k=="xtra_coef_b_u_zb_czb"){ c.mesh.conv_boundary[3][2].factor=v; continue; }
   if(k=="xtra_dist_b_u_zb_czb"){ c.mesh.conv_boundary[3][2].distance=v; continue; }
   if(k=="xtra_coef_a_u_zb_czb"){ c.mesh.conv_boundary[3][3].factor=v; continue; }
   if(k=="xtra_dist_a_u_zb_czb"){ c.mesh.conv_boundary[3][3].distance=v; continue; }
   if(k=="tol_correction_norm"){ c.solver.coupled_newton.tol_correction_norm=v; continue; }
   if(k=="tol_max_correction"){ c.solver.coupled_newton.tol_max_correction=v; continue; }
   if(k=="tol_correction_high_t_limit"){ c.solver.coupled_newton.tol_correction_high_T_limit=v; continue; }
   if(k=="tol_correction_norm_high_t"){ c.solver.coupled_newton.tol_correction_norm_high_T=v; continue; }
   if(k=="tol_max_correction_high_t"){ c.solver.coupled_newton.tol_max_correction_high_T=v; continue; }
   if(k=="tol_correction_extreme_t_limit"){ c.solver.coupled_newton.tol_correction_extreme_T_limit=v; continue; }
   if(k=="tol_correction_norm_extreme_t"){ c.solver.coupled_newton.tol_correction_norm_extreme_T=v; continue; }
   if(k=="tol_max_correction_extreme_t"){ c.solver.coupled_newton.tol_max_correction_extreme_T=v; continue; }
   if(k=="corr_coeff_limit"){ c.solver.coupled_newton.corr_coeff_limit=v; continue; }
   if(k=="scale_correction_norm"){ c.solver.coupled_newton.scale_correction_norm=v; continue; }
   if(k=="scale_max_correction"){ c.solver.coupled_newton.scale_max_correction=v; continue; }
   if(k=="solver_itermin"){ c.solver.coupled_newton.solver_itermin=static_cast<int>(v); continue; }
   if(k=="solver_itermin_until_reduce_min_corr_coeff"){ c.solver.coupled_newton.solver_itermin_until_reduce_min_corr_coeff=static_cast<int>(v); continue; }
   if(k=="solver_reduced_min_corr_coeff"){ c.solver.coupled_newton.solver_reduced_min_corr_coeff=v; continue; }
   if(k=="ignore_min_corr_coeff_for_scale_max_correction"){ c.solver.coupled_newton.ignore_min_corr_coeff_for_scale_max_correction=v==1.; continue; }
   if(k=="do_solver_damping_for_neg_xa"){ c.solver.coupled_newton.do_solver_damping_for_neg_xa=v==1.; continue; }
   if(k=="min_xa_hard_limit"){ c.solver.coupled_newton.min_xa_hard_limit=v; continue; }
   if(k=="min_xa_hard_limit_for_hight"){ c.solver.coupled_newton.min_xa_hard_limit_for_highT=v; continue; }
   if(k=="logt_max_for_min_xa_hard_limit"){ c.solver.coupled_newton.logT_max_for_min_xa_hard_limit=v; continue; }
   if(k=="logt_min_for_min_xa_hard_limit_for_hight"){ c.solver.coupled_newton.logT_min_for_min_xa_hard_limit_for_highT=v; continue; }
   if(k=="solver_max_tries_before_reject"){ c.solver.coupled_newton.solver_max_tries_before_reject=static_cast<int>(v); continue; }
   if(k=="max_tries1"){ c.solver.coupled_newton.max_tries1=static_cast<int>(v); continue; }
   if(k=="max_tries_for_retry"){ c.solver.coupled_newton.max_tries_for_retry=static_cast<int>(v); continue; }
   if(k=="max_tries_after_5_retries"){ c.solver.coupled_newton.max_tries_after_5_retries=static_cast<int>(v); continue; }
   if(k=="max_tries_after_10_retries"){ c.solver.coupled_newton.max_tries_after_10_retries=static_cast<int>(v); continue; }
   if(k=="max_tries_after_20_retries"){ c.solver.coupled_newton.max_tries_after_20_retries=static_cast<int>(v); continue; }
   if(k=="sum_xa_hard_limit"){ c.solver.coupled_newton.sum_xa_hard_limit=v; continue; }
   if(k=="sum_xa_hard_limit_for_hight"){ c.solver.coupled_newton.sum_xa_hard_limit_for_highT=v; continue; }
   if(k=="logt_max_for_sum_xa_hard_limit"){ c.solver.coupled_newton.logT_max_for_sum_xa_hard_limit=v; continue; }
   if(k=="logt_min_for_sum_xa_hard_limit_for_hight"){ c.solver.coupled_newton.logT_min_for_sum_xa_hard_limit_for_highT=v; continue; }
   if(k=="xa_clip_limit"){ c.solver.coupled_newton.xa_clip_limit=v; continue; }
   if(k=="min_chem_eqn_scale"){ c.solver.coupled_newton.min_chem_eqn_scale=v; continue; }
   if(k=="dedt_eqn_r_scale"){ c.solver.coupled_newton.dedt_eqn_r_scale=v; continue; }
   if(k=="xa_scale"){ c.solver.coupled_newton.xa_scale=v; continue; }
   if(k=="hydro_mtx_max_allowed_abs_dlogt"){ c.solver.coupled_newton.hydro_mtx_max_allowed_abs_dlogT=v; continue; }
   if(k=="hydro_mtx_max_allowed_abs_dlogrho"){ c.solver.coupled_newton.hydro_mtx_max_allowed_abs_dlogRho=v; continue; }
   if(k=="min_logt_for_hydro_mtx_max_allowed"){ c.solver.coupled_newton.min_logT_for_hydro_mtx_max_allowed=v; continue; }
   if(k=="hydro_mtx_max_allowed_logt"){ c.solver.coupled_newton.hydro_mtx_max_allowed_logT=v; continue; }
   if(k=="hydro_mtx_max_allowed_logrho"){ c.solver.coupled_newton.hydro_mtx_max_allowed_logRho=v; continue; }
   if(k=="hydro_mtx_min_allowed_logt"){ c.solver.coupled_newton.hydro_mtx_min_allowed_logT=v; continue; }
   if(k=="hydro_mtx_min_allowed_logrho"){ c.solver.coupled_newton.hydro_mtx_min_allowed_logRho=v; continue; }
   if(k=="use_gradt_actual_vs_gradt_mlt_for_t_gradient_eqn"){ c.solver.coupled_newton.use_gradT_actual_vs_gradT_MLT_for_T_gradient_eqn=v==1.; continue; }
   if(k=="use_dprad_dm_form_of_t_gradient_eqn"){ c.solver.coupled_newton.use_dPrad_dm_form_of_T_gradient_eqn=v==1.; continue; }
   if(k=="use_flux_limiting_with_dprad_dm_form"){ c.solver.coupled_newton.use_flux_limiting_with_dPrad_dm_form=v==1.; continue; }
   if(k=="min_kap_for_dprad_dm_eqn"){ c.solver.coupled_newton.min_kap_for_dPrad_dm_eqn=v; continue; }
   if(k=="max_logt_for_mlt"){ c.solver.coupled_newton.max_logT_for_mlt=v; continue; }
   if(k=="static_mlt_face_chemical_override"){ c.solver.coupled_newton.static_mlt_face_chemical_override=v==1.; continue; }
   if(k=="mlt_implementation"){ c.solver.coupled_newton.mlt_implementation=int(v); continue; }
   if(k=="convective_memory"){ c.solver.convective_memory=v==1.; continue; }
   if(k=="ms_gradient_protection"){ c.solver.ms_gradient_protection=v==1.; continue; }
   if(k=="ms_mesh_dx_target"){ c.solver.ms_mesh_dx_target=v; continue; }
   if(k=="ms_mesh_merge_dx"){ c.solver.ms_mesh_merge_dx=v; continue; }
   if(k=="ms_boost_reference_varcontrol"){ c.solver.ms_boost_reference_varcontrol=v; continue; }
   if(k=="hg_convective_growth_soft"){ c.solver.hg_convective_growth_soft=v; continue; }
   if(k=="hg_convective_teff_soft"){ c.solver.hg_convective_teff_soft=v; continue; }
   if(k=="hg_convective_teff_hard"){ c.solver.hg_convective_teff_hard=v; continue; }
   if(k=="steps_before_use_tdc"){ c.solver.coupled_newton.steps_before_use_TDC=int(v); continue; }
   if(k=="v_drag_factor"){ c.solver.coupled_newton.v_drag_factor=v; continue; }
   if(k=="v_drag"){ c.solver.coupled_newton.v_drag=v; continue; }
   if(k=="q_for_v_drag_full_off"){ c.solver.coupled_newton.q_for_v_drag_full_off=v; continue; }
   if(k=="q_for_v_drag_full_on"){ c.solver.coupled_newton.q_for_v_drag_full_on=v; continue; }
   if(k=="tdc_include_eturb_in_energy_equation"){ c.solver.coupled_newton.tdc.include_eturb_in_energy_equation=v!=0.; continue; }
   if(k=="tdc_alpha_c"){ c.solver.coupled_newton.tdc.alpha_C=v; continue; }
   if(k=="tdc_alpha_s"){ c.solver.coupled_newton.tdc.alpha_S=v; continue; }
   if(k=="tdc_alpha_d"){ c.solver.coupled_newton.tdc.alpha_D=v; continue; }
   if(k=="tdc_alpha_r"){ c.solver.coupled_newton.tdc.alpha_R=v; continue; }
   if(k=="delta_lgt_max_limit"){ c.solver.maximum_temperature.soft=v; continue; }
   if(k=="delta_lgt_max_hard_limit"){ c.solver.maximum_temperature.hard=v; continue; }
   if(k=="delta_lgt_max_limit_lgt_min"){ c.solver.maximum_temperature_min_log=v; continue; }
   if(k=="delta_lgt_max_at_high_t_limit"){ c.solver.maximum_temperature_high.soft=v; continue; }
   if(k=="delta_lgt_max_at_high_t_hard_limit"){ c.solver.maximum_temperature_high.hard=v; continue; }
   if(k=="delta_lgt_max_at_high_t_limit_lgt_min"){ c.solver.maximum_temperature_high_min_log=v; continue; }
   if(k=="delta_lgl_nuc_at_high_t_limit"){ c.solver.nuclear_power_high_T.soft=v; continue; }
   if(k=="delta_lgl_nuc_at_high_t_hard_limit"){ c.solver.nuclear_power_high_T.hard=v; continue; }
   if(k=="delta_lgl_nuc_at_high_t_limit_lgt_min"){ c.solver.delta_lgL_nuc_at_high_T_limit_lgT_min=v; continue; }
   if(k=="max_lgt_for_lgl_nuc_limit"){ c.solver.max_lgT_for_lgL_nuc_limit=v; continue; }
   if(k=="dt_div_dt_cell_collapse_limit"){ c.solver.cell_collapse.soft=v; continue; }
   if(k=="dt_div_dt_cell_collapse_hard_limit"){ c.solver.cell_collapse.hard=v; continue; }
   if(k=="lnuc_div_l_zams_limit"){ c.solver.near_zams_nuclear_ratio=v; continue; }
   if(k=="delta_lgt_max_limit_only_after_near_zams"){ c.solver.maximum_temperature_after_zams=v!=0.; continue; }
   if(k=="delta_lgt_cntr_limit_only_after_near_zams"){ c.solver.central_temperature_after_zams=v!=0.; continue; }
   if(k=="tdc_alpha_m"){ c.solver.coupled_newton.tdc.alpha_M=v; continue; }
   if(k=="tdc_alpha_m_use_explicit_mlt_vc_in_momentum_equation"){ c.solver.coupled_newton.tdc.explicit_mlt_vc_in_momentum=v!=0.; continue; }
   if(k=="mlt_pturb_factor"){ c.solver.coupled_newton.tdc.mlt_Pturb_factor=v; continue; }
   if(k=="tdc_alpha_pt"){ c.solver.coupled_newton.tdc.alpha_Pt=v; continue; }
   if(k=="include_mlt_corr_to_tdc"){ c.solver.coupled_newton.tdc.include_mlt_correction=v!=0.; continue; }
   if(k=="use_tdc_enthalpy_flux_limiter"){ c.solver.coupled_newton.tdc.enthalpy_flux_limiter=v!=0.; continue; }
   if(k=="remove_small_d_limit"){ c.solver.coupled_newton.remove_small_D_limit=v; continue; }
   if(k=="max_conv_vel_div_csound"){ c.solver.coupled_newton.max_conv_vel_div_csound=v; continue; }
   if(k=="max_conv_vel_div_csound_maxq"){ c.solver.coupled_newton.max_conv_vel_div_csound_maxq=v; continue; }
   if(k=="steps_before_use_velocity_time_centering"){ c.solver.coupled_newton.steps_before_use_velocity_time_centering=static_cast<int>(v); continue; }
   if(k=="include_p_in_velocity_time_centering"){ c.solver.coupled_newton.include_P_in_velocity_time_centering=v==1.; continue; }
   if(k=="p_theta_for_velocity_time_centering"){ c.solver.coupled_newton.P_theta_for_velocity_time_centering=v; continue; }
   if(k=="max_logt_for_include_p_and_l_in_velocity_time_centering"){ c.solver.coupled_newton.max_logT_for_include_P_and_L_in_velocity_time_centering=v; continue; }
   if(k=="use_rsp_form_of_scale_height"){ c.solver.coupled_newton.use_rsp_form_of_scale_height=v==1.; continue; }
   if(k=="alt_scale_height_flag"){ c.solver.coupled_newton.alt_scale_height_flag=v==1.; continue; }
   if(k=="max_logt_for_k_below_const_q"){ c.mass_adjust.max_logT_for_k_below_const_q=v; continue; }
   if(k=="min_q_for_k_below_const_q"){ c.mass_adjust.min_q_for_k_below_const_q=v; continue; }
   if(k=="max_logt_for_k_const_mass"){ c.mass_adjust.max_logT_for_k_const_mass=v; continue; }
   if(k=="max_q_for_k_const_mass"){ c.mass_adjust.max_q_for_k_const_mass=v; continue; }
   if(k=="min_q_for_k_const_mass"){ c.mass_adjust.min_q_for_k_const_mass=v; continue; }
   if(k=="max_dq"){ c.mesh.max_dq=v; continue; }
   if(k=="min_dq_for_split"){ c.mesh.min_dq_for_split=v; continue; }
   if(k=="max_center_cell_dq"){ c.mesh.max_center_cell_dq=v; continue; }
   if(k=="max_surface_cell_dq"){ c.mesh.max_surface_cell_dq=v; continue; }
   if(k=="mesh_max_allowed_ratio"){ c.mesh.mesh_max_allowed_ratio=v; continue; }
   if(k=="min_dq"){ c.mesh.min_dq=v; continue; }
   if(k=="min_dq_for_xa"){ c.mesh.min_dq_for_xa=v; continue; }
   if(k=="min_dq_for_xa_convective"){ c.mesh.min_dq_for_xa_convective=v; continue; }
   if(k=="min_dq_for_logt"){ c.mesh.min_dq_for_logT=v; continue; }
   if(k=="min_surface_cell_dq"){ c.mesh.min_surface_cell_dq=v; continue; }
   if(k=="mesh_min_dlnr"){ c.mesh.mesh_min_dlnR=v; continue; }
   if(k=="mesh_min_dr_div_cs"){ c.mesh.mesh_min_dr_div_cs=v; continue; }
   if(k=="mesh_min_dr_div_drstar"){ c.mesh.mesh_min_dr_div_dRstar=v; continue; }
   if(k=="max_num_subcells"){ c.mesh.max_num_subcells=static_cast<int>(v); continue; }
   if(k=="max_num_merge_cells"){ c.mesh.max_num_merge_cells=static_cast<int>(v); continue; }
   if(k=="max_num_merge_surface_cells"){ c.mesh.max_num_merge_surface_cells=static_cast<int>(v); continue; }
   if(k=="mesh_min_k_old_for_split"){ c.mesh.mesh_min_k_old_for_split=static_cast<int>(v); continue; }
   if(k=="mesh_max_k_old_for_split"){ c.mesh.mesh_max_k_old_for_split=static_cast<int>(v); continue; }
   if(k=="mesh_ok_to_merge"){ c.mesh.mesh_ok_to_merge=v==1.; continue; }
   if(k=="merge_if_dlnr_too_small"){ c.mesh.merge_if_dlnR_too_small=v==1.; continue; }
   if(k=="merge_if_dr_div_cs_too_small"){ c.mesh.merge_if_dr_div_cs_too_small=v==1.; continue; }
   if(k=="merge_if_dr_div_drstar_too_small"){ c.mesh.merge_if_dr_div_dRstar_too_small=v==1.; continue; }
   if(k=="use_hydro_merge_limits_in_mesh_plan"){ c.mesh.use_hydro_merge_limits_in_mesh_plan=v==1.; continue; }
   if(k=="merge_amr_du_div_cs_limit_only_for_compression"){ c.mesh.merge_amr_du_div_cs_limit_only_for_compression=v==1.; continue; }
   if(k=="merge_amr_inhibit_at_jumps"){ c.mesh.merge_amr_inhibit_at_jumps=v==1.; continue; }
   if(k=="merge_amr_max_abs_du_div_cs"){ c.mesh.merge_amr_max_abs_du_div_cs=v; continue; }
   if(k=="max_delta_x_for_merge"){ c.mesh.max_delta_x_for_merge=v; continue; }
   if(k=="use_gold_tolerances"){ c.solver.use_gold_tolerances=v==1.; continue; }
   if(k=="use_gold2_tolerances"){ c.solver.use_gold2_tolerances=v==1.; continue; }
   if(k=="convergence_ignore_equl_residuals"){ c.solver.convergence_ignore_equL_residuals=v==1.; continue; }
   if(k=="min_dt"){ c.min_dt=v; continue; }
   if(k=="delta_lgl_h_limit"){ c.solver.nuclear_power[0].soft=v; continue; }
   if(k=="delta_lgl_h_hard_limit"){ c.solver.nuclear_power[0].hard=v; continue; }
   if(k=="lgl_h_drop_factor"){ c.solver.nuclear_power[0].drop_factor=v; continue; }
   if(k=="delta_lgl_he_limit"){ c.solver.nuclear_power[1].soft=v; continue; }
   if(k=="delta_lgl_he_hard_limit"){ c.solver.nuclear_power[1].hard=v; continue; }
   if(k=="lgl_he_drop_factor"){ c.solver.nuclear_power[1].drop_factor=v; continue; }
   if(k=="delta_lgl_z_limit"){ c.solver.nuclear_power[2].soft=v; continue; }
   if(k=="delta_lgl_z_hard_limit"){ c.solver.nuclear_power[2].hard=v; continue; }
   if(k=="lgl_z_drop_factor"){ c.solver.nuclear_power[2].drop_factor=v; continue; }
   if(k=="varcontrol_dt_limit_ratio_hard_max"){ c.solver.varcontrol_hard_ratio=v; continue; }
   if(k=="min_allowed_varcontrol_target"){ c.solver.min_allowed_varcontrol_target=v; continue; }
   if(k=="time_delta_coeff"){ c.solver.time_delta_coeff=v; continue; }
   if(k=="delta_lg_xne_drop_only"){ c.solver.central_log_abundance_drop_only[4]=v==1.; continue; }
   if(k=="delta_lg_xne_cntr_limit"){ c.solver.central_log_abundance[4].soft=v; continue; }
   if(k=="delta_lg_xne_cntr_hard_limit"){ c.solver.central_log_abundance[4].hard=v; continue; }
   if(k=="delta_lg_xne_cntr_min"){ c.solver.central_log_abundance_min[4]=v; continue; }
   if(k=="delta_lg_xne_cntr_max"){ c.solver.central_log_abundance_max[4]=v; continue; }
   if(k=="delta_lg_xsi_drop_only"){ c.solver.central_log_abundance_drop_only[5]=v==1.; continue; }
   if(k=="delta_lg_xsi_cntr_limit"){ c.solver.central_log_abundance[5].soft=v; continue; }
   if(k=="delta_lg_xsi_cntr_hard_limit"){ c.solver.central_log_abundance[5].hard=v; continue; }
   if(k=="delta_lg_xsi_cntr_min"){ c.solver.central_log_abundance_min[5]=v; continue; }
   if(k=="delta_lg_xsi_cntr_max"){ c.solver.central_log_abundance_max[5]=v; continue; }
   if(k=="delta_dx_div_x_cntr_min"){ c.solver.central_relative_min=v; continue; }
   if(k=="delta_dx_div_x_cntr_max"){ c.solver.central_relative_max=v; continue; }
   if(k=="delta_dx_div_x_cntr_limit"){ c.solver.central_relative_abundance.soft=v; continue; }
   if(k=="delta_dx_div_x_cntr_hard_limit"){ c.solver.central_relative_abundance.hard=v; continue; }
   if(k=="delta_dx_div_x_drop_only"){ c.solver.central_relative_drop_only=v==1.; continue; }
   if(k=="max_timestep_factor_at_high_t"){ c.solver.max_timestep_factor_at_high_T=v; continue; }
   if(k=="min_logt_for_max_timestep_factor_at_high_t"){ c.solver.min_logT_for_max_timestep_factor_at_high_T=v; continue; }
   if(k=="delta_lg_xh_drop_only"){ c.solver.central_log_abundance_drop_only[0]=v==1.; continue; }
   if(k=="delta_lg_xhe_drop_only"){ c.solver.central_log_abundance_drop_only[1]=v==1.; continue; }
   if(k=="delta_lg_xc_drop_only"){ c.solver.central_log_abundance_drop_only[2]=v==1.; continue; }
   if(k=="delta_lg_xo_drop_only"){ c.solver.central_log_abundance_drop_only[3]=v==1.; continue; }
   if(k=="dx_nuc_drop_limit"){ c.solver.nuclear_depletion_limit=v; continue; }
   if(k=="dx_nuc_drop_hard_limit"){ c.solver.nuclear_depletion_hard_limit=v; continue; }
   if(k=="rel_error_in_energy_limit"){ c.solver.energy_error_limit=v; continue; }
   if(k=="rel_error_in_energy_hard_limit"){ c.solver.energy_error_hard_limit=v; continue; }
   if(k=="delta_lgt_limit"){ c.solver.local_change[0].soft=v; continue; }
   if(k=="delta_lgt_hard_limit"){ c.solver.local_change[0].hard=v; continue; }
   if(k=="delta_lgt_limit_min_lgt"){ c.solver.local_change[0].min_log=v; continue; }
   if(k=="delta_lgrho_limit"){ c.solver.local_change[1].soft=v; continue; }
   if(k=="delta_lgrho_hard_limit"){ c.solver.local_change[1].hard=v; continue; }
   if(k=="delta_lgrho_limit_min_lgrho"){ c.solver.local_change[1].min_log=v; continue; }
   if(k=="delta_lgp_limit"){ c.solver.local_change[2].soft=v; continue; }
   if(k=="delta_lgp_hard_limit"){ c.solver.local_change[2].hard=v; continue; }
   if(k=="delta_lgp_limit_min_lgp"){ c.solver.local_change[2].min_log=v; continue; }
   if(k=="delta_lge_limit"){ c.solver.local_change[3].soft=v; continue; }
   if(k=="delta_lge_hard_limit"){ c.solver.local_change[3].hard=v; continue; }
   if(k=="delta_lge_limit_min_lge"){ c.solver.local_change[3].min_log=v; continue; }
   if(k=="delta_lgr_limit"){ c.solver.local_change[4].soft=v; continue; }
   if(k=="delta_lgr_hard_limit"){ c.solver.local_change[4].hard=v; continue; }
   if(k=="delta_lgr_limit_min_lgr"){ c.solver.local_change[4].min_log=v; continue; }
   if(k=="delta_lgt_cntr_limit"){ c.solver.central_structure[0].soft=v; continue; }
   if(k=="delta_lgt_cntr_hard_limit"){ c.solver.central_structure[0].hard=v; continue; }
   if(k=="delta_lgrho_cntr_limit"){ c.solver.central_structure[1].soft=v; continue; }
   if(k=="delta_lgrho_cntr_hard_limit"){ c.solver.central_structure[1].hard=v; continue; }
   if(k=="delta_lgp_cntr_limit"){ c.solver.central_structure[2].soft=v; continue; }
   if(k=="delta_lgp_cntr_hard_limit"){ c.solver.central_structure[2].hard=v; continue; }
   if(k=="delta_xh_cntr_limit"){ c.solver.central_abundance[0].soft=v; continue; }
   if(k=="delta_xh_cntr_hard_limit"){ c.solver.central_abundance[0].hard=v; continue; }
   if(k=="delta_xhe_cntr_limit"){ c.solver.central_abundance[1].soft=v; continue; }
   if(k=="delta_xhe_cntr_hard_limit"){ c.solver.central_abundance[1].hard=v; continue; }
   if(k=="delta_xc_cntr_limit"){ c.solver.central_abundance[2].soft=v; continue; }
   if(k=="delta_xc_cntr_hard_limit"){ c.solver.central_abundance[2].hard=v; continue; }
   if(k=="delta_xne_cntr_limit"){ c.solver.central_abundance[3].soft=v; continue; }
   if(k=="delta_xne_cntr_hard_limit"){ c.solver.central_abundance[3].hard=v; continue; }
   if(k=="delta_xo_cntr_limit"){ c.solver.central_abundance[4].soft=v; continue; }
   if(k=="delta_xo_cntr_hard_limit"){ c.solver.central_abundance[4].hard=v; continue; }
   if(k=="delta_xsi_cntr_limit"){ c.solver.central_abundance[5].soft=v; continue; }
   if(k=="delta_xsi_cntr_hard_limit"){ c.solver.central_abundance[5].hard=v; continue; }
   if(k=="delta_lg_xh_cntr_limit"){ c.solver.central_log_abundance[0].soft=v; continue; }
   if(k=="delta_lg_xh_cntr_hard_limit"){ c.solver.central_log_abundance[0].hard=v; continue; }
   if(k=="delta_lg_xh_cntr_min"){ c.solver.central_log_abundance_min[0]=v; continue; }
   if(k=="delta_lg_xh_cntr_max"){ c.solver.central_log_abundance_max[0]=v; continue; }
   if(k=="delta_lg_xhe_cntr_limit"){ c.solver.central_log_abundance[1].soft=v; continue; }
   if(k=="delta_lg_xhe_cntr_hard_limit"){ c.solver.central_log_abundance[1].hard=v; continue; }
   if(k=="delta_lg_xhe_cntr_min"){ c.solver.central_log_abundance_min[1]=v; continue; }
   if(k=="delta_lg_xhe_cntr_max"){ c.solver.central_log_abundance_max[1]=v; continue; }
   if(k=="delta_lg_xc_cntr_limit"){ c.solver.central_log_abundance[2].soft=v; continue; }
   if(k=="delta_lg_xc_cntr_hard_limit"){ c.solver.central_log_abundance[2].hard=v; continue; }
   if(k=="delta_lg_xc_cntr_min"){ c.solver.central_log_abundance_min[2]=v; continue; }
   if(k=="delta_lg_xc_cntr_max"){ c.solver.central_log_abundance_max[2]=v; continue; }
   if(k=="delta_lg_xo_cntr_limit"){ c.solver.central_log_abundance[3].soft=v; continue; }
   if(k=="delta_lg_xo_cntr_hard_limit"){ c.solver.central_log_abundance[3].hard=v; continue; }
   if(k=="delta_lg_xo_cntr_min"){ c.solver.central_log_abundance_min[3]=v; continue; }
   if(k=="delta_lg_xo_cntr_max"){ c.solver.central_log_abundance_max[3]=v; continue; }
   if(k=="dh_limit"){ c.solver.abundance_change[0].absolute.soft=v; continue; }
   if(k=="dh_hard_limit"){ c.solver.abundance_change[0].absolute.hard=v; continue; }
   if(k=="dh_limit_min_h"){ c.solver.abundance_change[0].absolute_min=v; continue; }
   if(k=="dh_div_h_limit"){ c.solver.abundance_change[0].relative.soft=v; continue; }
   if(k=="dh_div_h_hard_limit"){ c.solver.abundance_change[0].relative.hard=v; continue; }
   if(k=="dh_div_h_limit_min_h"){ c.solver.abundance_change[0].relative_min=v; continue; }
   if(k=="dh_decreases_only"){ c.solver.abundance_change[0].decreases_only=v==1.; continue; }
   if(k=="dhe_limit"){ c.solver.abundance_change[1].absolute.soft=v; continue; }
   if(k=="dhe_hard_limit"){ c.solver.abundance_change[1].absolute.hard=v; continue; }
   if(k=="dhe_limit_min_he"){ c.solver.abundance_change[1].absolute_min=v; continue; }
   if(k=="dhe_div_he_limit"){ c.solver.abundance_change[1].relative.soft=v; continue; }
   if(k=="dhe_div_he_hard_limit"){ c.solver.abundance_change[1].relative.hard=v; continue; }
   if(k=="dhe_div_he_limit_min_he"){ c.solver.abundance_change[1].relative_min=v; continue; }
   if(k=="dhe_decreases_only"){ c.solver.abundance_change[1].decreases_only=v==1.; continue; }
   if(k=="dhe3_limit"){ c.solver.abundance_change[2].absolute.soft=v; continue; }
   if(k=="dhe3_hard_limit"){ c.solver.abundance_change[2].absolute.hard=v; continue; }
   if(k=="dhe3_limit_min_he3"){ c.solver.abundance_change[2].absolute_min=v; continue; }
   if(k=="dhe3_div_he3_limit"){ c.solver.abundance_change[2].relative.soft=v; continue; }
   if(k=="dhe3_div_he3_hard_limit"){ c.solver.abundance_change[2].relative.hard=v; continue; }
   if(k=="dhe3_div_he3_limit_min_he3"){ c.solver.abundance_change[2].relative_min=v; continue; }
   if(k=="dhe3_decreases_only"){ c.solver.abundance_change[2].decreases_only=v==1.; continue; }
   if(k=="dx_limit"){ c.solver.abundance_change[3].absolute.soft=v; continue; }
   if(k=="dx_hard_limit"){ c.solver.abundance_change[3].absolute.hard=v; continue; }
   if(k=="dx_limit_min_x"){ c.solver.abundance_change[3].absolute_min=v; continue; }
   if(k=="dx_div_x_limit"){ c.solver.abundance_change[3].relative.soft=v; continue; }
   if(k=="dx_div_x_hard_limit"){ c.solver.abundance_change[3].relative.hard=v; continue; }
   if(k=="dx_div_x_limit_min_x"){ c.solver.abundance_change[3].relative_min=v; continue; }
   if(k=="dx_decreases_only"){ c.solver.abundance_change[3].decreases_only=v==1.; continue; }
   if(k=="dx_mix_dist_limit"){ c.solver.abundance_mix_distance=v; continue; }
   if(k=="delta_lgl_limit"){ c.solver.surface_luminosity.soft=v; continue; }
   if(k=="delta_lgl_hard_limit"){ c.solver.surface_luminosity.hard=v; continue; }
   if(k=="delta_lgteff_limit"){ c.solver.effective_temperature.soft=v; continue; }
   if(k=="delta_lgteff_hard_limit"){ c.solver.effective_temperature.hard=v; continue; }
   if(k=="delta_hr_limit"){ c.solver.hr_distance.soft=v; continue; }
   if(k=="delta_hr_hard_limit"){ c.solver.hr_distance.hard=v; continue; }
   if(k=="dl_div_l_limit"){ c.solver.local_luminosity.soft=v; continue; }
   if(k=="dl_div_l_hard_limit"){ c.solver.local_luminosity.hard=v; continue; }
   if(k=="delta_log_eps_nuc_limit"){ c.solver.local_nuclear_rate.soft=v; continue; }
   if(k=="delta_log_eps_nuc_hard_limit"){ c.solver.local_nuclear_rate.hard=v; continue; }
   if(k=="delta_lgl_nuc_cat_limit"){ c.solver.local_nuclear_category.soft=v; continue; }
   if(k=="delta_lgl_nuc_cat_hard_limit"){ c.solver.local_nuclear_category.hard=v; continue; }
   if(k=="delta_ye_hight_limit"){ c.solver.high_temperature_ye.soft=v; continue; }
   if(k=="delta_ye_hight_hard_limit"){ c.solver.high_temperature_ye.hard=v; continue; }
   if(k=="delta_lg_star_mass_limit"){ c.solver.mass_change.soft=v; continue; }
   if(k=="delta_lg_star_mass_hard_limit"){ c.solver.mass_change.hard=v; continue; }
   if(k=="delta_mdot_limit"){ c.solver.mass_loss_rate_change.soft=v; continue; }
   if(k=="delta_mdot_hard_limit"){ c.solver.mass_loss_rate_change.hard=v; continue; }
   if(k=="dt_div_min_dr_div_cs_limit"){ c.solver.sound_crossing.soft=v; continue; }
   if(k=="dt_div_min_dr_div_cs_hard_limit"){ c.solver.sound_crossing.hard=v; continue; }
   if(k=="delta_lgl_nuc_limit"){ c.solver.nuclear_power[3].soft=v; continue; }
   if(k=="delta_lgl_nuc_hard_limit"){ c.solver.nuclear_power[3].hard=v; continue; }
   if(k=="lgl_h_burn_min"){ c.solver.nuclear_power[0].min_log=v; continue; }
   if(k=="lgl_h_burn_relative_limit"){ c.solver.nuclear_power[0].relative_dex=v; continue; }
   if(k=="lgl_he_burn_min"){ c.solver.nuclear_power[1].min_log=v; continue; }
   if(k=="lgl_he_burn_relative_limit"){ c.solver.nuclear_power[1].relative_dex=v; continue; }
   if(k=="lgl_z_burn_min"){ c.solver.nuclear_power[2].min_log=v; continue; }
   if(k=="lgl_z_burn_relative_limit"){ c.solver.nuclear_power[2].relative_dex=v; continue; }
   if(k=="lgl_nuc_burn_min"){ c.solver.nuclear_power[3].min_log=v; continue; }
   if(k=="lgl_nuc_drop_factor"){ c.solver.nuclear_power[3].drop_factor=v; continue; }
   if(k=="delta_lgl_limit_l_min"){ c.solver.surface_luminosity_min=v; continue; }
   if(k=="delta_hr_ds_l"){ c.solver.hr_luminosity_weight=v; continue; }
   if(k=="delta_hr_ds_teff"){ c.solver.hr_temperature_weight=v; continue; }
   if(k=="dl_div_l_limit_min_l"){ c.solver.local_luminosity_min=v; continue; }
   if(k=="lgl_nuc_cat_burn_min"){ c.solver.local_category_min_log=v; continue; }
   if(k=="lgl_nuc_mix_dist_limit"){ c.solver.nuclear_mix_distance=v; continue; }
   if(k=="mint_for_hight_ye_limit"){ c.solver.ye_min_temperature=v; continue; }
   if(k=="delta_mdot_atol"){ c.solver.mass_loss_atol=v; continue; }
   if(k=="delta_mdot_rtol"){ c.solver.mass_loss_rtol=v; continue; }
   if(k=="timestep_dt_factor"){ c.solver.timestep_dt_factor=v; continue; }
   if(k=="new_u_flag"){ c.solver.new_u_flag=v==1.; continue; }
   if(k=="timestep_factor_for_retries"){ c.solver.timestep_factor_for_retries=v; continue; }
   if(k=="include_l_in_correction_limits"){ c.solver.coupled_newton.include_L_in_correction_limits=v==1.; continue; }
   if(k=="ignore_species_in_max_correction"){ c.solver.coupled_newton.ignore_species_in_max_correction=v==1.; continue; }
   if(k=="min_timestep_factor"){ c.solver.min_timestep_factor=v; continue; }
   if(k=="dx_nuc_drop_limit_at_high_t"){ c.solver.nuclear_depletion_high_t=v; continue; }
   if(k=="dx_nuc_drop_min_yrs_for_dt"){ c.solver.nuclear_depletion_min_years=v; continue; }
   if(k=="dx_nuc_drop_min_x_limit"){ c.solver.nuclear_depletion_min_abundance=v; continue; }
   if(k=="check_delta_lgl_pp"){ c.solver.limit_nuclear_category[0]=v==1.; continue; }
   if(k=="check_delta_lgl_cno"){ c.solver.limit_nuclear_category[1]=v==1.; continue; }
   if(k=="check_delta_lgl_3alf"){ c.solver.limit_nuclear_category[2]=v==1.; continue; }
   if(k=="check_delta_lgl_c12_alpha"){ c.solver.limit_nuclear_category[3]=v==1.; continue; }
   if(k=="check_delta_lgl_o16_alpha"){ c.solver.limit_nuclear_category[4]=v==1.; continue; }
   if(k=="check_delta_lgl_ne20_alpha"){ c.solver.limit_nuclear_category[5]=v==1.; continue; }
   if(k=="check_delta_lgl_n14_alpha"){ c.solver.limit_nuclear_category[6]=v==1.; continue; }
   if(k=="check_delta_lgl_mg24_alpha"){ c.solver.limit_nuclear_category[7]=v==1.; continue; }
   if(k=="check_delta_lgl_cc"){ c.solver.limit_nuclear_category[8]=v==1.; continue; }
   if(k=="check_delta_lgl_co"){ c.solver.limit_nuclear_category[9]=v==1.; continue; }
   if(k=="check_delta_lgl_oo"){ c.solver.limit_nuclear_category[10]=v==1.; continue; }
   if(k=="limit_for_rel_error_in_energy_conservation"){ c.solver.total_energy_error.soft=v; continue; }
   if(k=="hard_limit_for_rel_error_in_energy_conservation"){ c.solver.total_energy_error.hard=v; continue; }
   if(k=="limit_for_rel_rate_in_energy_conservation"){ c.solver.total_energy_error_rate.soft=v; continue; }
   if(k=="hard_limit_for_rel_rate_in_energy_conservation"){ c.solver.total_energy_error_rate.hard=v; continue; }
   if(k=="newton_iterations_limit"){ c.solver.newton_step_limits[0].soft=int(v); continue; }
   if(k=="newton_iterations_hard_limit"){ c.solver.newton_step_limits[0].hard=int(v); continue; }
   if(k=="gold_newton_iterations_limit"){ c.solver.newton_step_limits[1].soft=int(v); continue; }
   if(k=="gold_newton_iterations_hard_limit"){ c.solver.newton_step_limits[1].hard=int(v); continue; }
   if(k=="gold2_newton_iterations_limit"){ c.solver.newton_step_limits[2].soft=int(v); continue; }
   if(k=="gold2_newton_iterations_hard_limit"){ c.solver.newton_step_limits[2].hard=int(v); continue; }
   if(k=="dx_nuc_drop_max_a_limit"){ c.solver.nuclear_depletion_max_mass_number=int(v); continue; }
   if(k=="retry_hold"){ c.solver.retry_hold_steps=int(v); continue; }
   if(k=="use_dt_low_pass_controller"){ c.solver.use_dt_low_pass_controller=v==1.; continue; }
   if(k=="include_l_in_error_est"){ c.solver.include_luminosity_in_varcontrol=v==1.; continue; }
   if(k=="varcontrol_target"){ c.varcontrol_target=v; continue; }
   if(k=="mesh_delta_coeff"){ c.mesh_delta_coeff=v; continue; }
   if(k=="mesh_p_weight"){ c.mesh.P_function_weight=v; continue; }
   if(k=="mesh_t_weight"){ c.mesh.T_function1_weight=v; continue; }
   if(k=="mesh_e_weight"){ c.mesh.internal_energy_weight=v; continue; }
   if(k=="mesh_t2_weight"){ c.mesh.temperature2_weight=v; continue; }
   if(k=="mesh_r_weight"){ c.mesh.radius_weight=v; continue; }
   if(k=="mesh_m_weight"){ c.mesh.mass_weight=v; continue; }
   if(k=="mesh_gradt_weight"){ c.mesh.gradT_weight=v; continue; }
   if(k=="mesh_kap_weight"){ c.mesh.opacity_weight=v; continue; }
   if(k=="mesh_tau_weight"){ c.mesh.optical_depth_weight=v; continue; }
   if(k=="mesh_omega_weight"){ c.mesh.rotation_weight=v; continue; }
   if(k=="mesh_he4_weight"){ c.mesh.He4_function_weight=v; continue; }
   if(k=="mesh_max_zones"){ c.mesh.max_allowed_nz=int(v); continue; }
   if(k=="mlt_gravity"){ c.gravity_dependent_mlt=v==1.; continue; }
   if(k=="max_dt"){ c.max_dt=v; continue; }
   if(k=="max_growth"){ c.max_growth=v; continue; }
 }
 if(c.solver.gradt_excess_lambda1>=0.&&c.solver.gradt_excess_lambda1<=c.solver.gradt_excess_lambda2)throw std::invalid_argument("Upper boost lambda must exceed lower lambda (or be negative)");
 if(c.solver.gradt_excess_min_log_tau_full_on<c.solver.gradt_excess_max_log_tau_full_off)throw std::invalid_argument("Full-on optical depth must not be below full-off depth");
 if(!(c.winds.hot_end>c.winds.hot_start&&c.winds.rich_h>c.winds.poor_h))
  throw std::invalid_argument("Wind transition upper bound must exceed its lower bound");
}
std::string console_help(){
 std::ostringstream o;o.imbue(std::locale::classic());o<<"Explodev v1.0 RC1A | Unified debug console\n"
 <<"set key=value [key=value ...]; star ...; reset star|controls|all|<key>\n"
 <<"help: command list; show: staged overrides; clear: remove all staged overrides.\n"
 <<"GUI saves set controls immediately and restores them at launch; star is session-only; later values override earlier ones. Invalid commands leave saved settings intact.\n"
 <<"Controls apply on next Start (including imported models). Imported composition is never overwritten.\n"
 <<"Reset restores the current configuration value. Model import uses the current mesh and timestep controls. Tighter settings may cost time.\n"
 <<"Example: set conv_boundary_sensitivity=2 mesh_x_sensitivity=1.5 var_control=0.02\n\n";
 std::vector<const Control*> sorted; for(const auto& c:controls)sorted.push_back(&c);
 std::sort(sorted.begin(),sorted.end(),[](const Control* a,const Control* b){return std::string(a->key)<std::string(b->key);});
 for(const auto* entry:sorted){const auto& c=*entry;o<<c.key<<" ["<<c.lo<<", "<<c.hi<<"] default="<<c.def<<" : "<<c.note<<'\n';}
 o<<"\nWind scheme identifiers:";
 for(size_t i=0;i<preset::wind_scheme_count;++i)o<<" "<<i<<"="<<preset::wind_names[i];
 o<<"\nExample: set low_T_RGB_wind=Reimers low_T_RGB_wind.eta_factor=0.4\n";
 o<<"\n"<<custom_star_help();return o.str();
}
std::string describe_console(const ConsoleSettings& s){
 std::ostringstream o;o.imbue(std::locale::classic());o<<std::setprecision(15)<<"custom_star = "<<bool(s.star)<<'\n';
 if(s.star)o<<describe_custom_star(*s.star);
 o<<"Numerical overrides for the current configuration:\n";
 if(s.values.empty())o<<"(none)\n";
 for(auto& [k,v]:s.values){
  o<<k<<" = ";
  if(wind_selector(k)&&v>=0&&v<preset::wind_scheme_count)o<<preset::wind_names[static_cast<size_t>(v)];
  else o<<v;
  o<<'\n';
 }return o.str();
}
}
