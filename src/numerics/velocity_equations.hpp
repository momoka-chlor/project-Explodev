#pragma once
#include "structure_equations.hpp"
#include "accurate_sum.hpp"
#include <stdexcept>
namespace star::numerics {
template<class S> S face_area(S r,double r0,bool centered,double pi4){return centered?pi4*(r*r+r*r0+r0*r0)/3.:pi4*r*r;}
template<class S> S inverse_radius_squared(S r,double r0,bool centered){return centered?1./(r*r0):1./(r*r);}
template<class S> S theta_value(S x,double x0,double theta){return theta*x+(1.-theta)*x0;}
template<class S> S face_speed(S v,double v0,bool centered){return centered?.5*(v+v0):v;}
template<class S> S face_kinetic_change(S v,double v0,bool active,bool before){S a=active?v:S(0.);double b=before?v0:0.;return .5*(a-b)*(a+b);}
template<class S> S radius_residual(bool zero,bool centered,S v,double v0,S dlnR,double r0,double dt,double cs){using std::expm1;return zero?v/cs:face_speed(v,v0,centered)*dt/r0-expm1(dlnR);}
template<class S> S face_acceleration(S v,double v0,double dt,bool local){return local?(v-v0)/dt:2.*v/dt;}
template<class S> S cell_u_momentum(S flux_in,S flux_out,S geometry,S gravity,S diffusion,S turbulent,S u,double u0,double dt,double dm,double energy0,double cs0,bool surface,double drag_accel=0.){const double scale=dt*std::max(std::abs(u0),cs0)/(energy0+.5*u0*u0)*(surface?.01:1.);S expected;
    if constexpr(std::is_arithmetic_v<S>)expected=static_cast<S>(accurate_sum(flux_in,-flux_out,geometry,gravity,diffusion,turbulent));
    else expected=accurate_ad_sum(flux_in,-flux_out,geometry,gravity,diffusion,turbulent);
    return scale*(expected/dm+drag_accel-(u-u0)/dt);}
template<class S> struct RiemannFace {S velocity,pressure;};
template<class S> RiemannFace<S> riemann_face(S uL,S uR,S PL,S PR,S rhoL,S rhoR,S gammaL,S gammaR,S dPdm,double dmL,double dmR,S rti=S(0.),S rsp2=S(0.)){
    using std::sqrt;
    const S csL=sqrt(gammaL*PL/rhoL),csR=sqrt(gammaR*PR/rhoR);
    PL=PL+.5*dmL*dPdm;PR=PR-.5*dmR*dPdm;
    const S Sl=(uL-csL<uR-csR)?uL-csL:uR-csR;
    const S Sr=(uR+csR>uL+csL)?uR+csR:uL+csL;
    const S den=rhoR*(Sr-uR)+rhoL*(uL-Sl);
    if(xad::value(den)==0.||!std::isfinite(xad::value(den)))throw std::domain_error("u_face denominator bad");
    const S Ss=(uR*rhoR*(Sr-uR)+uL*rhoL*(uL-Sl)+(PL-PR))/den;
    const S left=rhoL*(uL-Sl)*(uL-Ss)+PL,right=rhoR*(uR-Sr)*(uR-Ss)+PR;
    return {Ss+rti+rsp2,.5*(left+right)};
}
template<class S> RiemannFace<S> surface_u_face(S u,S eos_pressure){return {u,eos_pressure};}
template<class S> S cell_u_kinetic_change(S u,double u0){return .5*(u-u0)*(u+u0);}

// Cell centered u carries cell-specific kinetic energy, unlike face-centered v.
inline std::vector<double> remap_cell_u(const std::vector<double>& old_m,const std::vector<double>& old_u,const std::vector<double>& new_m){
    if(old_m.size()!=old_u.size()||old_m.empty()||new_m.empty()||new_m.back()>old_m.back())
        throw std::domain_error("u remap invalid mass domain");
    std::vector<double> result(new_m.size());
    size_t j=0; double lo=0.;
    for(size_t i=0;i<new_m.size();++i){
        const double hi=new_m[i],dm=hi-lo;
        if(!(dm>0.))throw std::domain_error("u remap nonpositive cell");
        while(j+1<old_m.size()&&old_m[j]<=lo)++j;
        long double sum=0.;size_t k=j;
        while(k<old_m.size()){
            const double left=k?old_m[k-1]:0.,right=old_m[k],overlap=std::min(hi,right)-std::max(lo,left);
            if(overlap>0.)sum+=(long double)overlap*old_u[k]*old_u[k];
            if(right>=hi)break;
            ++k;
        }
        result[i]=std::copysign(std::sqrt(double(sum/dm)),old_u[std::min(k,old_u.size()-1)]);
        lo=hi;
    }
    return result;
}
// Integrate retained old mass independently of the overlap remapper.
inline double kinetic_remap_error(const std::vector<double>& old_m,const std::vector<double>& old_u,
                                  const std::vector<double>& new_m,const std::vector<double>& new_u){
    if(old_m.size()!=old_u.size()||new_m.size()!=new_u.size()||old_m.empty()||new_m.empty())throw std::invalid_argument("kinetic audit sizes");
    beta1::DD old_ke,new_ke;const double retained=new_m.back();
    for(size_t k=0;k<old_m.size();++k){
        const double a=k?old_m[k-1]:0.,b=std::min(retained,old_m[k]);
        if(b>a)old_ke+=beta1::DD(b-a)*beta1::DD(old_u[k])*beta1::DD(old_u[k]);
    }
    for(size_t k=0;k<new_m.size();++k){
        const double a=k?new_m[k-1]:0.;
        new_ke+=beta1::DD(new_m[k]-a)*beta1::DD(new_u[k])*beta1::DD(new_u[k]);
    }
    return std::abs((new_ke-old_ke).value())/std::max(1.,std::abs(old_ke.value()));
}

}
