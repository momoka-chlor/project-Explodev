#pragma once
// Port of turb/private/{tdc,tdc_support}.f90 and turb/public/turb.f90::set_TDC.
// LGPL-3.0-or-later; original copyright MESA Team 2010-2021.
// A nested first-order jet carries the Z derivative and the mixed Z/structure
// derivatives (auto_diff_real_tdc contract). Outer S is scalar or star AD.
#include "mlt_face.hpp"
#include "tdc_controls.hpp"
#include <cmath>
#include <stdexcept>
namespace star::numerics {
template<class S> struct TdcJet {
    S val{}, dz{};
    TdcJet()=default;
    TdcJet(S v,S d=S(0.)):val(v),dz(d){}
    friend TdcJet operator+(TdcJet a,TdcJet b){return {a.val+b.val,a.dz+b.dz};}
    friend TdcJet operator-(TdcJet a,TdcJet b){return {a.val-b.val,a.dz-b.dz};}
    friend TdcJet operator-(TdcJet a){return {-a.val,-a.dz};}
    friend TdcJet operator*(TdcJet a,TdcJet b){return {a.val*b.val,a.dz*b.val+a.val*b.dz};}
    friend TdcJet operator/(TdcJet a,TdcJet b){S v=a.val/b.val;return {v,(a.dz-v*b.dz)/b.val};}
};
template<class S> TdcJet<S> tdc_exp(TdcJet<S> x){using std::exp;S v=exp(x.val);return {v,v*x.dz};}
template<class S> TdcJet<S> tdc_sqrt(TdcJet<S> x){using std::sqrt;S v=sqrt(x.val);return {v,x.dz/(2.*v)};}
template<class S> TdcJet<S> tdc_tanh(TdcJet<S> x){using std::tanh;if(x.val>50.)return {S(1.)};if(x.val< -50.)return {S(-1.)};S v=tanh(x.val);return {v,(1.-v*v)*x.dz};}
template<class S> TdcJet<S> tdc_tan(TdcJet<S> x){using std::tan;S v=tan(x.val);return {v,(1.+v*v)*x.dz};}
template<class S> TdcJet<S> tdc_atan(TdcJet<S> x){using std::atan;return {atan(x.val),x.dz/(1.+x.val*x.val)};}
template<class S> struct TdcInfo {
    TdcControls controls; double alpha,dt,sigma,pi;
    S A0,c0,L,L0,gradL,grada,T,rho,dV,Cp,kap,Hp,Gamma,Eq_div_w,h;
};
template<class S> TdcJet<S> tdc_Af(double dt,TdcJet<S> A0,TdcJet<S> xi0,TdcJet<S> xi1,TdcJet<S> xi2,double pi){
    using J=TdcJet<S>;auto c=[](double x){return J(S(x));};
    const J J2=xi1*xi1-c(4.)*xi0*xi2;
    if(J2.val>0.){
        const J j=tdc_sqrt(J2),h=tdc_tanh(c(.25*dt)*j);
        J a=(h*(c(2.)*xi0+A0*xi1)+A0*j)/(h*(xi1+c(2.)*A0*xi2)-j);
        return a.val<0.?-a:a;
    }
    if(J2.val<0.){
        const J j=tdc_sqrt(-J2),jt=c(.25*dt)*j,y=xi1+c(2.)*A0*xi2;
        J root=tdc_atan(xi1/j)-tdc_atan(y/j);
        if(root.val>pi)root=root-c(pi);
        else if(root.val< -pi)root=root+c(2.*pi);
        else if(root.val<0.)root=root+c(pi);
        if(jt.val<root.val)return (-xi1+j*tdc_tan(jt+tdc_atan(y/j)))/(c(2.)*xi2);
        return c(0.);
    }
    return A0;
}
template<class S> struct TdcQ {TdcJet<S> Q,Af;};
template<class S> TdcQ<S> tdc_compute_Q(const TdcInfo<S>& i,TdcJet<S> Y){
    using J=TdcJet<S>;auto c=[](double x){return J(S(x));};auto j=[](S x){return J(x);};
    const auto& t=i.controls;const double ss=std::sqrt(2./3.);
    J env=Y;
    if(Y.val>0.&&t.include_mlt_correction)env=Y*j(i.Gamma/(1.+i.Gamma));
    J scale=c(1.);
    if(env.val>0.&&t.enthalpy_flux_limiter){
        const J X=j(i.Cp*i.T/i.h)*c(.5*i.alpha*t.alpha_S)*env;
        if(X.val>=.95){
            J fl=c(1.);
            if(X.val<1.){const J z=(X-c(.95))/c(.05),p=z*z*z*(c(10.)+z*(c(-15.)+c(6.)*z));fl=X+(c(1.)-X)*p;}
            scale=fl/X;
        }
    }
    const J xi0=j(t.alpha_S*.5*ss*i.alpha*i.Cp*i.T/i.Hp*i.grada)*scale*env+j(i.Eq_div_w);
    const S gammaR=t.alpha_R*2.*std::sqrt(3.)/(i.alpha*i.Hp);
    const S DR=4.*i.sigma*gammaR*gammaR*i.T*i.T*i.T/(i.rho*i.rho*i.Cp*i.kap);
    const J xi1=-j(DR+t.alpha_Pt*(2./3.)*i.rho*i.dV/i.dt);
    const J xi2=-j(t.alpha_D*(8./3.)*ss/(i.alpha*i.Hp));
    const J Af=tdc_Af(i.dt,j(i.A0),xi0,xi1,xi2,i.pi);
    return {j(i.L-i.L0*i.gradL)-j(i.L0)*Y-j(i.c0)*Af*env,Af};
}
template<class S> TdcQ<S> tdc_at_Z(const TdcInfo<S>& i,bool positive,S z){
    auto y=tdc_exp(TdcJet<S>(z,S(1.)));return tdc_compute_Q(i,positive?y:-y);
}
template<class S> bool tdc_same_sign(S a,S b){return (a>0.&&b>0.)||(a<0.&&b<0.);}
template<class S> bool tdc_bracket_newton(const TdcInfo<S>& i,double scale,bool positive,S lo,S hi,S& Y,int& iterations){
    S qlo=tdc_at_Z(i,positive,lo).Q.val,qhi=tdc_at_Z(i,positive,hi).Q.val;
    if(tdc_same_sign(qlo,qhi))return false;
    S z=(lo+hi)/2.;
    for(int it=0;it<30;++it){
        z=(lo+hi)/2.;S q=tdc_at_Z(i,positive,z).Q.val;
        if(tdc_same_sign(q,qhi)){hi=z;qhi=q;}
        else if(tdc_same_sign(q,qlo)){lo=z;qlo=q;}
        if(hi-lo<1.){z=(lo+hi)/2.;break;}
    }
    bool have=false;
    for(int it=1;it<=200;++it){
        auto q=tdc_at_Z(i,positive,z).Q;
        using std::abs;using std::exp;
        if(abs(q.val)/scale<=1e-8&&have){Y=positive?exp(z):-exp(z);iterations=it;return true;}
        if(q.val>0.&&q.dz<0.)lo=z;
        else if(q.val>0.&&q.dz>0.)hi=z;
        else if(q.val<0.&&q.dz<0.)hi=z;
        else lo=z;
        if(!std::isfinite(xad::value(q.dz))||abs(q.dz)<1e-99)return false;
        S corr=-q.val/q.dz,znew=z;
        for(int line=0;line<5;++line){
            if(abs(corr)<1e-13&&have){Y=positive?exp(znew):-exp(znew);iterations=it;return true;}
            znew=z+corr;have=true;
            if(znew>hi)znew=(z+hi)/2.;
            else if(znew<lo)znew=(z+lo)/2.;
            if(abs(tdc_at_Z(i,positive,znew).Q.val)<abs(q.val))break;
            corr=.5*corr;
        }
        z=znew;
    }
    return false;
}
template<class S> bool tdc_solve(const TdcInfo<S>& i,double scale,S& Y,S& vc,int& iterations){
    if(!(i.dt>0.)||!(i.alpha>0.)||!(scale>0.))return false;
    const S lb=-100.,ub=100.;iterations=0;
    const S radY=(i.L-i.L0*i.gradL)/i.L0;
    const bool positive=tdc_compute_Q(i,TdcJet<S>(S(0.))).Q.val>0.;
    if(positive){
        if(!tdc_bracket_newton(i,scale,true,lb,ub,Y,iterations))return false;
    }else if(i.A0<1e-10||tdc_at_Z(i,false,lb).Af.val<=0.){
        Y=radY;
    }else{
        S z0=ub;
        if(tdc_at_Z(i,false,ub).Af.val<=0.){
            S a=lb,b=ub;
            for(int k=0;k<50;++k){S m=(a+b)/2.;if(tdc_at_Z(i,false,m).Af.val>0.)a=m;else b=m;if(b-a<1e-4)break;}
            z0=a;
        }
        S a=lb,b=z0,da=tdc_at_Z(i,false,a).Q.dz,db=tdc_at_Z(i,false,b).Q.dz;
        if(!tdc_same_sign(da,db)){
            for(int k=0;k<50;++k){S m=(a+b)/2.,d=tdc_at_Z(i,false,m).Q.dz;
                if(tdc_same_sign(d,db)){b=m;db=d;}else if(tdc_same_sign(d,da)){a=m;da=d;}
                if(b-a<1e-4)break;}
            const S z1=(a+b)/2.;
            if(tdc_at_Z(i,false,z1).Q.val<0.)Y=radY;
            else if(!tdc_bracket_newton(i,scale,false,lb,z1,Y,iterations)&&
                    !tdc_bracket_newton(i,scale,false,z1,z0,Y,iterations))return false;
        }else if(tdc_at_Z(i,false,z0).Q.val>0.){
            if(!tdc_bracket_newton(i,scale,false,lb,z0,Y,iterations))return false;
        }else Y=radY;
    }
    vc=std::sqrt(2./3.)*tdc_compute_Q(i,TdcJet<S>(Y)).Af.val;
    return std::isfinite(xad::value(Y))&&std::isfinite(xad::value(vc));
}
template<class S> MltFaceResult<S> set_TDC(const MltFace<S>& f,double alpha,S gradL,double rad,double c,double pi,double Gm,
    double dt,double vc_start,double scale,const TdcControls& ctl,S Eq_div_w=S(0.),double max_velocity=1e99){
    using std::pow;
    const auto mlt=calc_MLT(f,alpha,gradL,rad,c,1e99,"Cox");
    const double ss=std::sqrt(2./3.);
    TdcInfo<S> i{ctl,alpha,dt,rad*c/4.,pi};
    i.L=16.*pi*rad*c*pow(f.T,4.)*f.g*f.r*f.r*f.gradr/(3.*f.P*f.kap);
    i.L0=16.*pi*rad*c*Gm*pow(f.T,4.)/(3.*f.P*f.kap);
    i.c0=ctl.alpha_C*alpha*.5*ss*f.rho*f.T*f.Cp*4.*pi*f.r*f.r;
    i.A0=vc_start/ss;i.gradL=gradL;i.grada=f.grada;
    i.T=f.T;i.rho=f.rho;i.dV=f.dV;i.Cp=f.Cp;i.kap=f.kap;i.Hp=f.Hp;
    i.Gamma=mlt.Gamma;i.Eq_div_w=Eq_div_w;i.h=f.energy+f.P/f.rho;
    S Y,vc;int iterations=0;
    if(!tdc_solve(i,scale,Y,vc,iterations))throw std::domain_error("TDC luminosity root failed");
    if(vc>max_velocity){
        vc=S(max_velocity);
        Y=(i.L-i.L0*i.gradL)/(i.L0+i.c0*ss*max_velocity*(ctl.include_mlt_correction?i.Gamma/(1.+i.Gamma):S(1.)));
    }
    return {Y+gradL,Y,vc,vc*f.Hp*alpha/3.,mlt.Gamma,vc>0.?1:0};
}
}
