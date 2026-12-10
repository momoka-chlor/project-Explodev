#pragma once
#include "solver_controls.hpp"
#include <cmath>
#include <algorithm>
namespace star::numerics {
template<class T> T face_average(T inner,T outer,double dmi,double dmo){const double a=dmo/(dmi+dmo);return a*inner+(1.-a)*outer;}
template<class T> T temperature_gradient_qhse(T ti,T to,T pi,T po,T grad,T r,double gravmass,double dmi,double dmo,double G,double pi4){
    const T area=pi4*r*r;
    const T ppoint=face_average(pi,po,dmi,dmo);
    const T tpoint=face_average(ti,to,dmi,dmo);
    const T pressure_step=G*gravmass*(dmi+dmo)*.5/(r*r*area);
    return (ti-to)/tpoint-grad*pressure_step/ppoint;
}
template<class T> T gradient_actual(T ti,T to,T pi,T po,T grad){using std::log;return grad*(log(po)-log(pi))-(log(to)-log(ti));}
template<class T> T gradient_dPrad(const Controls& ctl,T ti,T to,T ki,T ko,T L,T r,T grad,T gradr,bool convection,double dmi,double dmo,double scale,double c,double arad,double pi4){
    using std::abs;using std::log;
    T Lrad=L;
    if(log(ti)/std::log(10.)<=T(ctl.max_logT_for_mlt)&&convection&&gradr>T(0.)&&abs(gradr-grad)>abs(gradr)*1e-5)Lrad=L*grad/gradr;
    const T kap=std::max(T(ctl.min_kap_for_dPrad_dm_eqn),face_average(ki,ko,dmi,dmo));
    const T area=pi4*r*r;const double dmbar=.5*(dmi+dmo);
    const T ti4=ti*ti*ti*ti,to4=to*to*to*to;
    T expected=-dmbar*kap*Lrad/(c*area*area);
    if(ctl.use_flux_limiting_with_dPrad_dm_form){const T R=area*abs(to4-ti4)/(dmbar*kap*.5*(to4+ti4));const T lambda=(6.+3.*R)/(6.+(3.+R)*R);expected=expected/lambda;}
    return (expected-(arad/3.)*(to4-ti4))/scale;
}
template<class T> T momentum_residual(T pi,T po,T pressure_step,double dmi,double dmo){return (pi-po-pressure_step)/face_average(pi,po,dmi,dmo);}
inline bool force_zero_v(const Controls& c,double q,double tau,double logT_start,double dt_years){return q>c.velocity_q_upper_bound||tau<c.velocity_tau_lower_bound||(logT_start<c.velocity_logT_lower_bound&&dt_years<c.max_dt_yrs_for_velocity_logT_lower_bound);}
inline bool velocity_time_centering(const Controls& c,int model_number,bool active){return c.steps_before_use_velocity_time_centering==0||(c.steps_before_use_velocity_time_centering>0&&model_number>=c.steps_before_use_velocity_time_centering);}
inline double radius_equation(bool zero,bool time_centered,double v,double v_start,double dlnR,double r_start,double dt,double cs_start){if(zero)return v/cs_start;const double vc=time_centered?.5*(v+v_start):v;return vc*dt/r_start-std::expm1(dlnR);}
}
