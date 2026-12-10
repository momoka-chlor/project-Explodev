#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#include "tdc_controls.hpp"
namespace star::numerics {
struct ResidualTiers {double tol_residual_norm1,tol_max_residual1; int iter_for_resid_tol2; double tol_residual_norm2,tol_max_residual2; int iter_for_resid_tol3; double tol_residual_norm3,tol_max_residual3;};
struct Controls {
 TdcControls tdc;
 bool static_mlt_face_chemical_override=true; // ablation: preserve static thermal MLT, use cell-min chemical D when false
 int mlt_implementation=1; // 0=Beta2C mixing family, 1=coupled mixing family
 int steps_before_use_TDC=-1; // static MLT default until TDC is independently validated
 double remove_small_D_limit=1e-6,max_conv_vel_div_csound=1e99,max_conv_vel_div_csound_maxq=-1.;
 ResidualTiers tolerance[3]={{1e-10,1e-9,6,1e90,1e90,15,1e90,1e90},{1e-11,1e-9,5,1e-8,1e-6,10,1e-6,1e-4},{1e-11,1e-9,5,1e-10,1e-8,10,1e-8,1e-5}};
 double tol_correction_norm=3e-5,tol_max_correction=3e-3;
 double tol_correction_high_T_limit=1e9,tol_correction_norm_high_T=3e-3,tol_max_correction_high_T=.3;
 double tol_correction_extreme_T_limit=6e9,tol_correction_norm_extreme_T=8e-3,tol_max_correction_extreme_T=.8;
 int steps_before_use_gold_tolerances=-1;
 double maxT_for_gold_tolerances=1e99;
 double corr_coeff_limit=.01, scale_correction_norm=.1, corr_param_factor=10., scale_max_correction=1e99;
 int solver_itermin=2, solver_itermin_until_reduce_min_corr_coeff=8, tiny_corr_coeff_limit=100;
 double solver_reduced_min_corr_coeff=.1, tiny_corr_factor=2.;
 bool ignore_too_large_correction=false, ignore_min_corr_coeff_for_scale_max_correction=false;
 bool do_solver_damping_for_neg_xa=true, scale_max_correction_for_negative_surf_lum=false;
 double max_frac_for_negative_surf_lum=.8;
 double min_xa_hard_limit=-1e-5, min_xa_hard_limit_for_highT=-3e-5;
 double logT_max_for_min_xa_hard_limit=9.49, logT_min_for_min_xa_hard_limit_for_highT=9.51;
 int solver_max_tries_before_reject=25, max_tries1=250,max_tries_for_retry=25,max_tries_after_5_retries=35,max_tries_after_10_retries=50,max_tries_after_20_retries=75;
 double corr_norm_jump_limit=1e99,max_corr_jump_limit=1e12;
 double resid_norm_jump_limit=1e99,max_resid_jump_limit=1e12;
 int max_num_surf_revisions=1; double max_abs_rel_change_surf_lnS=5e-4;
 double sum_xa_hard_limit=5e-4,sum_xa_hard_limit_for_highT=1e-3;
 double logT_max_for_sum_xa_hard_limit=9.40,logT_min_for_sum_xa_hard_limit_for_highT=9.44;
 double xa_clip_limit=1e-99,min_chem_eqn_scale=1.,dedt_eqn_r_scale=1e8,xa_scale=1e-5,correction_xa_limit=5e-3;
 double hydro_mtx_max_allowed_abs_dlogT=99.,hydro_mtx_max_allowed_abs_dlogRho=99.;
 double min_logT_for_hydro_mtx_max_allowed=-1e99,hydro_mtx_max_allowed_logT=12.,hydro_mtx_max_allowed_logRho=12.;
 double hydro_mtx_min_allowed_logT=1.,hydro_mtx_min_allowed_logRho=-100.;
 bool use_gradT_actual_vs_gradT_MLT_for_T_gradient_eqn=false,use_dPrad_dm_form_of_T_gradient_eqn=false,use_flux_limiting_with_dPrad_dm_form=false;
 double min_kap_for_dPrad_dm_eqn=1e-4,max_logT_for_mlt=99.;
 double velocity_q_upper_bound=1e99,velocity_tau_lower_bound=-1e99,velocity_logT_lower_bound=-1e99,max_dt_yrs_for_velocity_logT_lower_bound=1e99;
 int steps_before_use_velocity_time_centering=-1;
 bool include_P_in_velocity_time_centering=false,include_L_in_velocity_time_centering=false,include_mlt_in_velocity_time_centering=false;
 double P_theta_for_velocity_time_centering=.5,L_theta_for_velocity_time_centering=.5,max_logT_for_include_P_and_L_in_velocity_time_centering=1e99;
 bool use_P_d_1_div_rho_form_of_work_when_time_centering_velocity=false,use_rsp_form_of_scale_height=false,alt_scale_height_flag=true;
 double min_q_for_drag=0.,drag_coefficient=0.;
 double v_drag_factor=0.,v_drag=0.,q_for_v_drag_full_off=.95,q_for_v_drag_full_on=.96;
 bool include_L_in_correction_limits=true,ignore_species_in_max_correction=false;
 bool include_u_in_correction_limits=true,include_v_in_correction_limits=true,include_w_in_correction_limits=true;
};
struct NormLimits{double mean,maximum;};
inline bool gold_enabled(bool use,int delay,bool scheduled){return delay<0?use:scheduled;}
inline NormLimits residual_limits(const Controls& c,int level,int iter){const auto& t=c.tolerance[level];return iter<t.iter_for_resid_tol2?NormLimits{t.tol_residual_norm1,t.tol_max_residual1}:iter<t.iter_for_resid_tol3?NormLimits{t.tol_residual_norm2,t.tol_max_residual2}:NormLimits{t.tol_residual_norm3,t.tol_max_residual3};}
inline NormLimits correction_limits(const Controls& c,double Tmax){return Tmax>=c.tol_correction_extreme_T_limit?NormLimits{c.tol_correction_norm_extreme_T,c.tol_max_correction_extreme_T}:Tmax>=c.tol_correction_high_T_limit?NormLimits{c.tol_correction_norm_high_T,c.tol_max_correction_high_T}:NormLimits{c.tol_correction_norm,c.tol_max_correction};}
inline bool residual_tests_disabled(NormLimits t){return t.mean>1e2&&t.maximum>1e2;}
inline bool convergence(NormLimits r,NormLimits c,double avg_r,double max_r,double avg_c,double max_c,double coeff){if(!std::isfinite(avg_r)||!std::isfinite(max_r)||!std::isfinite(avg_c)||!std::isfinite(max_c))return false;if(residual_tests_disabled(r))return avg_c<=c.mean&&max_c<=c.maximum;return avg_r<=r.mean&&max_r<=r.maximum&&avg_c<=c.mean*coeff&&max_c<=c.maximum*coeff;}
inline int iteration_budget(const Controls& c,bool first,int retries){return first?c.max_tries1:retries>20?c.max_tries_after_20_retries:retries>10?c.max_tries_after_10_retries:retries>5?c.max_tries_after_5_retries:retries>0?c.max_tries_for_retry:c.solver_max_tries_before_reject;}
inline double correction_bound(const Controls& c,int iter,double mean,double maximum,double& minimum){double a=1.,b=1.;if(mean>c.scale_correction_norm)a=std::min(a,c.scale_correction_norm/mean);if(maximum*a>c.scale_max_correction)b=c.scale_max_correction/maximum;if(iter>c.solver_itermin_until_reduce_min_corr_coeff&&minimum==1.&&c.solver_reduced_min_corr_coeff<1.)minimum=c.solver_reduced_min_corr_coeff;a=std::max(minimum,a);if(!c.ignore_min_corr_coeff_for_scale_max_correction)b=std::max(minimum,b);return std::min(a,b);}
inline double current_min_xa_hard_limit(const Controls& c,double logTc){if(logTc<=c.logT_max_for_min_xa_hard_limit)return c.min_xa_hard_limit;if(logTc>=c.logT_min_for_min_xa_hard_limit_for_highT)return c.min_xa_hard_limit_for_highT;double a=(logTc-c.logT_max_for_min_xa_hard_limit)/(c.logT_min_for_min_xa_hard_limit_for_highT-c.logT_max_for_min_xa_hard_limit);return a*c.min_xa_hard_limit_for_highT+(1.-a)*c.min_xa_hard_limit;}
inline double current_sum_xa_hard_limit(const Controls& c,double logTc){if(logTc<=c.logT_max_for_sum_xa_hard_limit)return c.sum_xa_hard_limit;if(logTc>=c.logT_min_for_sum_xa_hard_limit_for_highT)return c.sum_xa_hard_limit_for_highT;const double a=(logTc-c.logT_max_for_sum_xa_hard_limit)/(c.logT_min_for_sum_xa_hard_limit_for_highT-c.logT_max_for_sum_xa_hard_limit);return a*c.sum_xa_hard_limit_for_highT+(1.-a)*c.sum_xa_hard_limit;}
inline double negative_abundance_alpha(double old,double delta,double hard){if(old<=1e-90||delta>=0.||old+delta>=0.)return 1.;return std::min(1.,-(old-.5*hard)/delta);}
inline double nonnegative_delta(double old,double delta,double minimum=0.){return delta<0.&&old+delta<0.?minimum-old:delta;}
inline double surface_luminosity_bound(const Controls& c,double old,double delta,double bound){return c.scale_max_correction_for_negative_surf_lum&&old>0.&&old+delta<0.?std::min(bound,-c.max_frac_for_negative_surf_lum*old/delta):bound;}
struct SolverMinima {double corr=1e99,max_corr=1e99,resid=1e99,max_resid=1e99;
 void observe(double c,double mc,double r,double mr){corr=std::min(corr,c);max_corr=std::min(max_corr,mc);resid=std::min(resid,r);max_resid=std::min(max_resid,mr);}
 const char* failure(const Controls& c,double a,double b,double d,double e)const{double jc=c.corr_norm_jump_limit==0.?1e99:c.corr_norm_jump_limit,jm=c.max_corr_jump_limit==0.?1e99:c.max_corr_jump_limit;if(a>jc*corr)return "avg correction jumped";if(d>c.resid_norm_jump_limit*resid)return "avg residual jumped";if(b>jm*max_corr)return "max correction jumped";if(e>c.max_resid_jump_limit*max_resid)return "max residual jumped";return nullptr;}
};
struct SurfaceRevision {int k_below_just_added=1,num_surf_revisions=0;double lnS_surface=0.,surf_lnS=0.;bool used_extra_iter_in_solver_for_accretion=false;};
inline int force_another_iteration(const Controls& c,int iter,SurfaceRevision& s){if(iter<c.solver_itermin)return 1;if(s.k_below_just_added>1&&s.num_surf_revisions<c.max_num_surf_revisions&&std::abs(s.lnS_surface-s.surf_lnS)>c.max_abs_rel_change_surf_lnS*std::max(s.lnS_surface,s.surf_lnS)){s.surf_lnS=s.lnS_surface;++s.num_surf_revisions;s.used_extra_iter_in_solver_for_accretion=true;return 1;}return 0;}
template<class Grid> double objective(const Grid& grid){double sum=0.;for(auto it=grid.rbegin();it!=grid.rend();++it)for(double r:*it)sum+=r*r;return sum*.5;}
template<class Entries,class Grid,class Vector> double slope(const Entries& entries,const Grid& residual,const Vector& direction,int width){long double value=0.;for(const auto& zone:entries)for(const auto& e:zone)value+=static_cast<long double>(residual[e.row/width][e.row%width])*e.v*direction[e.col];return static_cast<double>(value);}
}
