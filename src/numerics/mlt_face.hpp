#pragma once
#include "structure_equations.hpp"
#include "x_dual.hpp"
#include <algorithm>
#include <cmath>
#include <string>
#include <type_traits>
#include <stdexcept>
namespace star::numerics {
// Recovered Round5 shared scalar/AD MLT face contract, not the native TDC solver.
template<class S> struct MltFace { S T,rho,P,kap,Cp,grada,chiRho,chiT,energy,dV,Hp,gradr,g,r,L,Chi_div_w,Eq_div_w; };
template<class S> MltFace<S> mlt_face(double dm0,double dm1,S T0,S T1,S rho0,S rho1,S P0,S P1,S kap0,S kap1,S cp0,S cp1,S ad0,S ad1,S pr0,S pr1,S pt0,S pt1,S e0,S e1,S r,S L,double G,double m,double rad,double c,double pi,bool alt_hp,bool rsp_hp,double rho_start,double r_start,double L_start,double P_start,bool centered,double ltheta,double ptheta){
    using std::sqrt;using std::pow;
    auto avg=[&](S a,S b){return face_average(a,b,dm0,dm1);};
    MltFace<S> f{};
    f.T=avg(T0,T1);f.rho=avg(rho0,rho1);f.P=avg(P0,P1);f.kap=avg(kap0,kap1);f.Cp=avg(cp0,cp1);f.grada=avg(ad0,ad1);
    f.chiRho=avg(rho0*pr0/P0,rho1*pr1/P1);f.chiT=avg(T0*pt0/P0,T1*pt1/P1);f.energy=avg(e0,e1);
    f.dV=rho_start>0.?1./f.rho-1./rho_start:S(0.);
    f.L=centered?ltheta*L+(1.-ltheta)*L_start:L;
    f.r=centered?.5*(r+r_start):r;
    const S Pface=f.P, g_un=G*m/(r*r);
    f.Hp=rsp_hp?avg(P0/rho0,P1/rho1)/g_un:Pface/(f.rho*g_un);
    if(alt_hp)f.Hp=std::min(f.Hp,sqrt(Pface/G)/f.rho);
    f.gradr=3.*f.kap*f.L*Pface/(16.*pi*rad*c*G*m*pow(f.T,4.));
    if(centered)f.P=ptheta*Pface+(1.-ptheta)*P_start;
    f.g=G*m/(f.r*f.r);
    return f;
}
template<class S> struct MltFaceResult {S gradT,Y_face,conv_vel,D,Gamma;int mixing_type=0;};
template<class S> S diffusion_conductance(S D,S radius,S rho,double pi4,double dmbar){const S area_rho=pi4*radius*radius*rho;return D*area_rho*area_rho/dmbar;}

// turb/private/mlt.f90 calc_MLT (user-provided merged lines 54--182).
// Algebraic root as upstream; value branches selected identically for scalar and AD.
template<class S> MltFaceResult<S> calc_MLT(const MltFace<S>& f,double alpha,S gradL,
    double rad,double c,double max_velocity=1e99,const std::string& option="Cox",
    double nu=8.,double hen_y=1./3.){
    using std::sqrt;using std::pow;using std::log;using std::exp;
    MltFaceResult<S> out{f.gradr,f.gradr-gradL,S(0.),S(0.),S(-1e99),0};
    if(!(f.gradr>gradL)||alpha<=0.||option=="none"||
       !(f.P>0.)||!(f.rho>0.)||!(f.kap>0.)||!(f.T>0.)||!(f.chiRho>0.))return out;
    const S Q=f.chiT/f.chiRho,Lambda=alpha*f.Hp;
    S a0,A;
    if(option=="Cox"||option=="TDC"){
        a0=9./4.;
        const S cv=f.Cp*f.g*Lambda*Lambda*f.rho*sqrt(Q*f.rho/(2.*f.P))/9.;
        const S rd=(4./3.*rad*c)*pow(f.T,3.)/(f.kap*f.rho);
        A=cv/rd;
    }else{
        double f1,f2,f3,f4;
        if(option=="Henyey"){f1=1./nu;f2=.5;f3=8./hen_y;f4=1./hen_y;}
        else if(option=="ML1"){f1=.125;f2=.5;f3=24.;f4=0.;}
        else if(option=="ML2"){f1=1.;f2=2.;f3=16.;f4=0.;}
        else if(option=="Mihalas"){f1=.125;f2=.5;f3=16.;f4=2.;}
        else throw std::domain_error("unknown MLT option");
        const S omega=Lambda*f.rho*f.kap,factor=f4/(omega*omega)+1.;
        a0=(3./16.*f2*f3)/factor;
        A=4.*f.Cp*sqrt(f1*f.P*Q*f.rho)*alpha*omega*factor/(f3*rad*c*pow(f.T,3.));
    }
    const S B=A*A/a0*(f.gradr-gradL),delta=a0*B;
    const S x=-2.+9.*a0+27.*a0*a0*delta;
    S f0=x;
    if(x<=1e100){const S p=-1.+3.*a0,disc=x*x+4.*p*p*p; if(disc>0.)f0=sqrt(disc);}
    S f1=x+f0;
    if(!(f1>0.))return out;
    f1=pow(f1,1./3.);
    S gamma=(std::pow(4.,1./3.)*f1+2.*std::pow(2.,1./3.)*(1.-3.*a0)/f1-2.)/(6.*a0);
    // At very small delta the Cardano expression suffers subtraction cancellation.
    // Evaluate the same cubic, not a different closure, with an implicit AD root.
    if(xad::value(delta)>0.&&xad::value(delta)<1e-7){
        gamma=delta;
        for(int k=0;k<4;++k)gamma-=(a0*gamma*gamma*gamma+gamma*gamma+gamma-delta)/(3.*a0*gamma*gamma+2.*gamma+1.);
    }
    if(!(gamma>0.)||!(A>0.))return out;
    S vc=alpha*sqrt(Q*f.P/(8.*f.rho))*gamma/A;
    // Source caps the value only; derivatives remain unchanged.
    if(xad::value(vc)>max_velocity){if constexpr(std::is_arithmetic_v<S>)vc=max_velocity;else vc.v=max_velocity;}
    // The cubic is a0*gamma^3 + gamma^2 + gamma = A^2*(gradr-gradL).
    // In an efficient convective shell zeta approaches one: evaluating
    // (1-zeta)*gradr destroys significant digits and their AD derivatives.
    // Eliminate zeta algebraically, retaining the same Cox/MLT root.
    // Compute gamma/A before multiplication to avoid overflow of A*A.
    const S gamma_over_A=gamma/A;
    const S excess=gamma_over_A*(gamma_over_A+1./A);
    if(!std::isfinite(xad::value(excess))||excess<0.)throw std::domain_error("MLT nonfinite gradient excess");
    out.Y_face=excess;
    out.gradT=gradL+excess;
    out.conv_vel=vc;out.D=vc*Lambda/3.;out.Gamma=gamma;out.mixing_type=out.Y_face>0.?1:0;
    return out;
}
}
