#pragma once
#include "mlt_face.hpp"
#include "../pre_ms.hpp"
namespace star::numerics {
// Pre-port Cox face state and closure, shared by scalar and automatic differentiation.
template<class S> MltFace<S> legacy_face(double dm0,double dm1,S t0,S t1,S rho0,S rho1,S p0,S p1,S kap0,S kap1,S cp0,S cp1,S ad0,S ad1,S pr0,S pr1,S pt0,S pt1,S r,S L,double m){
    using std::log;using std::exp;using std::pow;
    const double w=dm0/(dm0+dm1);
    auto interp=[&](S a,S b){return exp((1.-w)*log(a)+w*log(b));};
    auto avg=[&](S a,S b){return (1.-w)*a+w*b;};
    MltFace<S> f{};f.T=interp(t0,t1);f.rho=interp(rho0,rho1);f.P=interp(p0,p1);f.kap=interp(kap0,kap1);f.Cp=avg(cp0,cp1);f.grada=avg(ad0,ad1);
    f.chiRho=f.rho*avg(pr0,pr1)/f.P;f.chiT=f.T*avg(pt0,pt1)/f.P;f.r=r;f.L=L;f.g=G*m/(r*r);f.Hp=f.P/(f.rho*f.g);
    f.gradr=3.*f.kap*L*f.P/(16.*pi*rad*c*G*m*pow(f.T,4.));return f;
}
template<class S> MltFaceResult<S> legacy_cox_face(const MltFace<S>& f,double alpha,S gradL,double cap=1e99){
    using std::sqrt;
    MltFaceResult<S> out{f.gradr,f.gradr-gradL,S(0.),S(0.),S(0.),0};
    if(!(f.gradr>gradL)||alpha<=0.)return out;
    Gas gas{};gas.p=xad::value(f.P);gas.ad=xad::value(f.grada);gas.cp=xad::value(f.Cp);
    gas.dPdrho=xad::value(f.chiRho*f.P/f.rho);gas.dPdT=xad::value(f.chiT*f.P/f.T);
    const auto v=cox_mlt(xad::value(f.gradr),gas,xad::value(f.rho),xad::value(f.T),xad::value(f.kap),xad::value(f.g),xad::value(f.r),alpha,xad::value(gradL-f.grada));
    if(!(v.efficiency>0.))return out;
    const S hp=f.P/(f.rho*f.g),len=std::min(alpha*hp,f.r),q=f.chiT/f.chiRho;
    if constexpr(std::is_arithmetic_v<S>){out.gradT=v.grad;out.conv_vel=std::min(v.velocity,cap);out.D=out.conv_vel*len/3.;out.Gamma=v.efficiency;}
    else{
        const S U=3.*rad*c*f.T*f.T*f.T/(f.Cp*f.rho*f.rho*f.kap*len*len)*sqrt(8.*hp/(f.g*q));
        const S excess=f.gradr-gradL,cubic=9./(8.*U);
        const double root=2.*xad::value(U)*v.efficiency;
        const double a=(xad::value(cubic)*root)*root*root/xad::value(excess),b=root*root/xad::value(excess),d=2.*xad::value(U)*root/xad::value(excess),den=3.*a+2.*b+d;
        if(!(den>0.)||!std::isfinite(den))throw std::domain_error("legacy Cox derivative singular");
        S x(root);for(size_t j=0;j<x.d.size();++j)x.d[j]=root*(excess.d[j]/xad::value(excess)+(a-d)*U.d[j]/xad::value(U))/den;
        const S e=x*x+2.*U*x;
        out.gradT=gradL>f.grada?gradL+e:f.grada+e/excess*(f.gradr-f.grada);
        out.conv_vel=len*sqrt(f.g*q/(8.*hp))*x;
        if(xad::value(out.conv_vel)>cap)out.conv_vel.v=cap;
        out.D=out.conv_vel*len/3.;out.Gamma=x/(2.*U);
    }
    out.Y_face=out.gradT-gradL;out.mixing_type=1;return out;
}
}
