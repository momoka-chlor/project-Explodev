#include "tables.hpp"
#include "thermo_results.hpp"
#include "interp1d.hpp"
#include "x_dual.hpp"
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <atomic>
#include <stdexcept>
#include "physics.hpp"
#include <cmath>
#include <algorithm>
#include <functional>
#include <sstream>
namespace star {
namespace {
std::atomic<unsigned long long> derivative_fallbacks{0};
struct Therm {double p,u,ne;};
Therm therm(double rho,double t,const Mix& y){
    if(!tables_active())throw std::runtime_error("Explodev .s4 pack required");
    if(!(rho>0 && t>0))throw std::domain_error("Invalid EOS input");
    double lt=std::log10(t),z=0,ions=0,ye=0;
    for(int i=0;i<NISO;i++){
        if(i>=3)z+=A[i]*y[i];
        ions+=y[i];ye+=ZNUC[i]*y[i];
    }
    double pr=rad*std::pow(t,4)/3;
    double wf=free_eos_weight(rho,t,y[0],z);
    double w=std::clamp((lt-6.5)/.5,0.,1.);
    w=w*w*w*(10.+w*(-15.+6.*w));
    Therm out{};
    if(wf>0 && wf<1 && w<1 && !opal_available(rho,t,y[0],z))wf=1;
    if(wf<1 && w<1){
        auto g=dt_therm(rho,t,y[0],z);
        out={(1-w)*(g.p+pr),(1-w)*g.u,(1-w)*rho*g.ne/mu};
    }
    if(wf<1 && w>0){
        auto el=helm_electrons(rho*ye,t);
        // Neutral-ground-state reference used by the low-T tables. Include
        // the ionization energy of the fully stripped nuclei on the HELM side.
        constexpr double binding_ev[NISO]={13.598,79.005,79.005,1030.1,1486.06,
                                            2043.81,3511.57,5450.89,7885.93,34621.5};
        double binding=0;
        for(int i=0;i<NISO;i++)binding+=y[i]*binding_ev[i]*ev/mu;
        double pi=rho*ions*kb*t/mu;
        out.p+=w*(pi+el.pressure+pr);
        out.u+=w*((1.5*pi+3*pr)/rho+ye*el.energy+binding);
        out.ne+=w*rho*ye/mu;
    }
    if(wf>0){
        auto f=free_eos_therm(rho,t,y[0],z);
        out.p=(1-wf)*out.p+wf*(f.p+pr);
        out.u=(1-wf)*out.u+wf*f.u;
        out.ne=(1-wf)*out.ne+wf*rho*f.ne/mu;
    }
    if(!(out.p>0 && std::isfinite(out.u) && out.ne>=0))throw std::domain_error("Invalid tabulated EOS");
    return out;
}

// Share the original branch selection between sample generation, the hot
// lookup eligibility check, and the direct EOS implementation.
BlendDerivatives effective_free_weight(double rho,double t,double x,double z,double helm){
    auto w=independent_free_weight(rho,t,x,z);
    if(w.value>0&&w.value<1&&helm<1&&!opal_available(rho,t,x,z))
        return {1,0,0,0,0,0};
    return w;
}
ThermDerivatives independent_therm(double rho,double t,const Mix& y,double x,double z,
                                    bool& composition_only,bool sampling=false){
    constexpr double ln10=2.302585092994046;
    auto wh=transition(std::log10(t),6.5,7.);
    const auto wb=effective_free_weight(rho,t,x,z,wh.value);
    composition_only=wb.value>=1||wh.value<=0;
    if(sampling&&!composition_only)return {};
    const double pr=rad*std::pow(t,4)/3;
    auto blend=[](const ThermDerivatives& a,const ThermDerivatives& b,double w,double wr,double wt){
        return ThermDerivatives{{(1-w)*a.value.p+w*b.value.p,(1-w)*a.value.u+w*b.value.u,(1-w)*a.value.ne+w*b.value.ne},
            (1-w)*a.dpdrho+w*b.dpdrho+wr*(b.value.p-a.value.p),
            (1-w)*a.dpdt+w*b.dpdt+wt*(b.value.p-a.value.p),
            (1-w)*a.dudrho+w*b.dudrho+wr*(b.value.u-a.value.u),
            (1-w)*a.dudt+w*b.dudt+wt*(b.value.u-a.value.u)};};
    auto low=[&](bool free){auto a=free?free_eos_therm_derivatives(rho,t,x,z):dt_therm_derivatives(rho,t,x,z);
        a.value.p+=pr;a.dpdt+=4*pr/t;a.value.ne*=rho/mu;return a;};
    auto high=[&](){
        double ions=0.,ye=0.;
        for(int i=0;i<NISO;++i){ions+=y[i];ye+=ZNUC[i]*y[i];}
        const double d=rho*ye;auto f=helm_potential(d,t);
        constexpr double binding_ev[NISO]={13.598,79.005,79.005,1030.1,1486.06,2043.81,3511.57,5450.89,7885.93,34621.5};
        double binding=0;for(int i=0;i<NISO;i++)binding+=y[i]*binding_ev[i]*ev/mu;
        const double p_i=rho*ions*kb*t/mu;
        return ThermDerivatives{{p_i+d*d*f.fd+pr,(1.5*p_i+3*pr)/rho+ye*(f.f-t*f.ft)+binding,rho*ye/mu},
            p_i/rho+ye*(2*d*f.fd+d*d*f.fdd),p_i/t+d*d*f.fdt+4*pr/t,
            -3*pr/(rho*rho)+ye*ye*(f.fd-t*f.fdt),1.5*p_i/(rho*t)+12*pr/(rho*t)-ye*t*f.ftt};};
    if(wb.value>=1)return low(true);
    ThermDerivatives a;
    if(wh.value<=0)a=low(false);else if(wh.value>=1)a=high();else a=blend(low(false),high(),wh.value,0,wh.dt/(t*ln10));
    if(wb.value>0)a=blend(a,low(true),wb.value,wb.dq/(rho*ln10),(wb.dt-2*wb.dq)/(t*ln10));
    return a;
}
TablePotential blend_table(const TablePotential& a,const TablePotential& b,
        double w,double wq,double wt,double wqq,double wqt,double wtt){
    const double df=b.f-a.f,dfq=b.fq-a.fq,dft=b.ft-a.ft;
    return {
        (1-w)*a.f+w*b.f,
        (1-w)*a.fq+w*b.fq+wq*df,
        (1-w)*a.ft+w*b.ft+wt*df,
        (1-w)*a.fqq+w*b.fqq+2*wq*dfq+wqq*df,
        (1-w)*a.fqt+w*b.fqt+wq*dft+wt*dfq+wqt*df,
        (1-w)*a.ftt+w*b.ftt+2*wt*dft+wtt*df,
        (1-w)*a.electron_fraction+w*b.electron_fraction
    };
}
void add_potential(TablePotential& a,const TablePotential& b){
    a.f+=b.f;a.fq+=b.fq;a.ft+=b.ft;
    a.fqq+=b.fqq;a.fqt+=b.fqt;a.ftt+=b.ftt;
}
TablePotential ideal_high_temperature(double rho,double t,const Mix& y){
    constexpr double ln10=2.30258509299404568402;
    constexpr double binding_ev[NISO]={13.598,79.005,79.005,1030.1,1486.06,
                                        2043.81,3511.57,5450.89,7885.93,34621.5};
    double ye=0,ion_f=0,ion_fq=0,ion_ft=0,ion_fqt=0,ion_ftt=0,binding=0;
    for(int i=0;i<NISO;i++){
        ye+=ZNUC[i]*y[i];
        if(y[i]<=0)continue;
        const double number_per_mass=y[i]/mu;
        const double mass=A[i]*mu;
        const double lambda=h/std::sqrt(2*pi*mass*kb*t);
        const double n=rho*y[i]/mu;
        const double log_phase=std::log(n*lambda*lambda*lambda);
        const double scale=kb*t*number_per_mass;
        ion_f+=scale*(log_phase-1);
        ion_fq+=ln10*scale;
        ion_ft+=ln10*scale*(log_phase-.5);
        ion_fqt+=ln10*ln10*scale;
        ion_ftt+=ln10*ln10*scale*log_phase;
        binding+=y[i]*binding_ev[i]*ev/mu;
    }
    const double d=rho*ye;
    auto el=helm_potential(d,t);
    const double ln2=ln10*ln10;
    TablePotential out{
        ion_f+binding+ye*el.f,
        ion_fq+ye*(d*ln10*el.fd),
        ion_ft+ye*(2*d*ln10*el.fd+t*ln10*el.ft),
        ye*(d*d*ln2*el.fdd+d*ln2*el.fd),
        ion_fqt+ye*(2*d*d*ln2*el.fdd+d*t*ln2*el.fdt+2*d*ln2*el.fd),
        ion_ftt+ye*(4*d*d*ln2*el.fdd+4*d*t*ln2*el.fdt+t*t*ln2*el.ftt
                     +4*d*ln2*el.fd+t*ln2*el.ft),
        ye
    };
    return out;
}
Gas gas_from_potential(double rho,double t,TablePotential f){
    constexpr double ln10=2.30258509299404568402;
    const double p=rho/ln10*f.fq;
    const double u=f.f-(f.ft-2*f.fq)/ln10;
    const double pr=f.fq/ln10+f.fqq/(ln10*ln10);
    const double pt=rho/(t*ln10*ln10)*(f.fqt-2*f.fqq);
    const double ur=(f.fq-(f.fqt-2*f.fqq)/ln10)/(rho*ln10);
    const double g=f.ft-2*f.fq;
    const double cv=(g/ln10-(f.ftt-4*f.fqt+4*f.fqq)/(ln10*ln10))/t;
    const double gamma3=(p/rho-rho*ur)/(t*cv);
    const double gamma1=rho*pr/p+t*pt/p*gamma3;
    const double ad=gamma3/gamma1;
    const double cp=cv+t*pt*pt/(rho*rho*pr);
    const double ne=rho*f.electron_fraction/mu;
    if(!(p>0&&pr>0&&cv>0&&cp>0&&gamma1>0&&std::isfinite(u)&&
         std::isfinite(pt)&&std::isfinite(ad)&&ne>=0))
    {
        std::ostringstream message;
        message<<"Invalid thermodynamically consistent EOS state at rho="<<rho<<" T="<<t
               <<" P="<<p<<" dPdrho="<<pr<<" Cv="<<cv<<" Cp="<<cp
               <<" Gamma1="<<gamma1<<" e="<<u<<" dPdT="<<pt<<" ad="<<ad<<" ne="<<ne;
        throw std::domain_error(message.str());
    }
    Gas gas{p,u,ne,ad,cv,cp,pr,pt};
    gas.gamma1=gamma1;gas.gamma3_minus_one=gamma3;
    gas.chi_t=t*pt/p;gas.chi_rho=rho*pr/p;gas.delta=t*pt/(rho*pr);gas.dUdrho=ur;
    return gas;
}
TablePotential consistent_potential(double rho,double t,const Mix& y){
    const double lt=std::log10(t);
    double z=0;
    for(int i=3;i<NISO;i++)z+=A[i]*y[i];
    const double x=y[0];
    const auto hot_weight=transition(lt,6.5,7.);
    const double w=hot_weight.value,wt=hot_weight.dt,wtt=hot_weight.dtt;

    TablePotential total{};

    BlendDerivatives wb{};

    if(has_free_eos()){
        wb=free_eos_weight_derivatives(rho,t,x,z);

        if(wb.value>0 && wb.value<1 &&
           w<1 && !opal_available(rho,t,x,z)){
            wb={1,0,0,0,0,0};
        }
    }

    if(wb.value<1){

        if(w<=0){
            total=dt_potential(rho,t,x,z);
        }
        else if(w>=1){
            total=ideal_high_temperature(rho,t,y);
        }
        else{
            auto low=dt_potential(rho,t,x,z);
            auto high=ideal_high_temperature(rho,t,y);

            total=blend_table(
                low,high,w,
                0,wt,0,0,wtt
            );
        }
    }

    if(wb.value>0){

        auto free=free_eos_potential(rho,t,x,z);

        if(wb.value>=1){
            total=free;
        }
        else{
            total=blend_table(
                total,free,wb.value,
                wb.dq,wb.dt,
                wb.dqq,wb.dqt,wb.dtt
            );
        }
    }

    const double frad=-rad*std::pow(t,4)/(3*rho);
    constexpr double ln10=2.30258509299404568402;
    const double ln2=ln10*ln10;
    TablePotential radiation{frad,-ln10*frad,2*ln10*frad,
                             ln2*frad,-2*ln2*frad,4*ln2*frad,0};
    add_potential(total,radiation);
    return total;
}

enum class DerivativeMode { analytic, finite_difference, maxwell, strict };
DerivativeMode derivative_mode(){
    static const auto mode=[](){
        const char* name=std::getenv("EXPLODEV_EOS_DERIVATIVES");
        if(name){
            if(std::strcmp(name,"finite_difference")==0)return DerivativeMode::finite_difference;
            if(std::strcmp(name,"maxwell")==0)return DerivativeMode::maxwell;
            if(std::strcmp(name,"analytic_strict")==0)return DerivativeMode::strict;
        }
        return DerivativeMode::analytic;
    }();
    return mode;
}
double metal_fraction(const Mix& y){
    double z=0.;
    for(int i=3;i<NISO;++i)z+=A[i]*y[i];
    return z;
}

struct ThermoResponse {
    double cp,cv,ad,gamma1,gamma3_minus_one,chi_t,chi_rho,delta;
};
ThermoResponse analytic_response(double rho,double t,const ThermDerivatives& d,bool maxwell){
    const double p=d.value.p, pr=d.dpdrho, pt=d.dpdt, cv=d.dudt, ur=d.dudrho;
    const double gamma3=maxwell?pt/(rho*cv):(p/rho-rho*ur)/(t*cv);
    const double gamma1=rho*pr/p+t*pt/p*gamma3;
    const double cp=maxwell?cv+t*pt*pt/(rho*rho*pr):cv+(p/(rho*rho)-ur)*pt/pr;
    return {cp,cv,gamma3/gamma1,gamma1,gamma3,t*pt/p,rho*pr/p,t*pt/(rho*pr)};
}
bool valid_response(const ThermDerivatives& d,const ThermoResponse& r){
    return d.value.p>0&&d.dpdrho>0&&r.cv>0&&r.cp>0&&r.gamma1>0&&
        std::isfinite(d.value.u)&&std::isfinite(d.dpdt)&&std::isfinite(r.cp)&&
        std::isfinite(r.gamma3_minus_one);
}
Gas gas_from_response(double rho,double t,const ThermDerivatives& d,const ThermoResponse& r){
    Gas gas{d.value.p,d.value.u,d.value.ne,r.ad,r.cv,r.cp,d.dpdrho,d.dpdt};
    gas.maxwell_defect=(rho*rho*d.dudrho+t*d.dpdt-d.value.p)/d.value.p;
    gas.gamma1=r.gamma1;gas.gamma3_minus_one=r.gamma3_minus_one;
    gas.chi_t=r.chi_t;gas.chi_rho=r.chi_rho;gas.delta=r.delta;gas.dUdrho=d.dudrho;
    return gas;
}
bool diagnostics_enabled(){
    static const bool enabled=[]{
        const char* value=std::getenv("EXPLODEV_EOS_DIAGNOSTICS");
        return value&&std::strcmp(value,"1")==0;
    }();
    return enabled;
}
struct QueryStats {
    std::atomic<unsigned long long> calls{0},exact{0},hits{0},knots{0},direct{0},derived{0},nanos{0};
    std::array<std::atomic<unsigned long long>,4> reason{};
} stats;
struct QueryTimer {
    using Clock=std::chrono::steady_clock;
    const bool enabled=diagnostics_enabled();
    const Clock::time_point start=enabled?Clock::now():Clock::time_point{};
    ~QueryTimer(){
        if(enabled){
            stats.calls.fetch_add(1,std::memory_order_relaxed);
            stats.nanos.fetch_add(std::chrono::duration_cast<std::chrono::nanoseconds>(
                Clock::now()-start).count(),std::memory_order_relaxed);
        }
    }
};
void record_direct(ResultMiss why){
    if(diagnostics_enabled()){
        stats.direct.fetch_add(1,std::memory_order_relaxed);
        stats.reason[static_cast<unsigned>(why)].fetch_add(1,std::memory_order_relaxed);
    }
}

}
namespace table_detail {
bool thermo_response_enabled(){
    const char* enabled=std::getenv("EXPLODEV_THERMO_RESULTS");
    return (enabled&&std::strcmp(enabled,"1")==0)&&!thermodynamically_consistent_tables()&&
        derivative_mode()!=DerivativeMode::finite_difference;
}
bool thermo_result_composition_only(double rho,double t,double lt,double x,double z){
    return lt<=6.5||effective_free_weight(rho,t,x,z,transition(lt,6.5,7.).value).value>=1.;
}
bool sample_thermo_result(double rho,double t,double x,double z,Gas& out){
    bool composition_only=false;
    const auto d=independent_therm(rho,t,{},x,z,composition_only,true);
    if(!composition_only||!(d.value.p>0&&d.dpdrho>0&&d.dudt>0))return false;
    const auto r=analytic_response(rho,t,d,derivative_mode()==DerivativeMode::maxwell);
    if(!valid_response(d,r)||!std::isfinite(r.cv)||!std::isfinite(r.ad)||
       !std::isfinite(r.gamma1)||!std::isfinite(r.chi_t)||!std::isfinite(r.chi_rho)||
       !std::isfinite(r.delta))return false;
    const auto gas=gas_from_response(rho,t,d,r);
    if(!std::isfinite(gas.p)||!std::isfinite(gas.ne)||gas.ne<0.||
       !std::isfinite(gas.dPdrho)||!std::isfinite(gas.dUdrho)||
       !std::isfinite(gas.maxwell_defect))return false;
    out=gas;
    return true;
}
}

// Derivative of the actual independent pure HELM response. The gradient is
// computed in four coordinates and chained to the ten mass fractions.
bool pure_helm_newton_gradient(double rho,double t,const Mix& y,std::array<Gas,2+NISO>& out){
    const auto mode=derivative_mode();
    if(t<=1e7||thermodynamically_consistent_tables()||mode==DerivativeMode::finite_difference)return false;
    const auto w=effective_free_weight(rho,t,y[0],metal_fraction(y),1.);
    if(w.value!=0.||w.dq!=0.||w.dt!=0.)return false;
    double ions=0.,ye=0.,binding=0.;
    constexpr double binding_ev[NISO]={13.598,79.005,79.005,1030.1,1486.06,2043.81,3511.57,5450.89,7885.93,34621.5};
    for(int k=0;k<NISO;++k){ions+=y[k];ye+=ZNUC[k]*y[k];binding+=y[k]*binding_ev[k]*ev/mu;}
    if(!(rho>0.&&ions>0.&&ye>0.))return false;
    using D=xad::Dual<4>;
    const D R=D::variable(rho,1,rho),T=D::variable(t,0,t),I=D::variable(ions,2),Y=D::variable(ye,3),d=R*Y;
    HelmPotential f{};std::array<double,4> h3{};
    if(!helm_potential_third(d.v,t,f,h3))return false;
    auto leaf=[&](double v,double dd,double dt){D x(v);for(int k=0;k<4;++k)x.d[k]=dd*d.d[k]+dt*T.d[k];return x;};
    const D F=leaf(f.f,f.fd,f.ft),Fd=leaf(f.fd,f.fdd,f.fdt),Ft=leaf(f.ft,f.fdt,f.ftt),Fdd=leaf(f.fdd,h3[0],h3[1]),Fdt=leaf(f.fdt,h3[1],h3[2]),Ftt=leaf(f.ftt,h3[2],h3[3]);
    const D pr=rad*xad::pow(T,4)/3.,pi=R*I*kb*T/mu;
    const D p=pi+d*d*Fd+pr,u=(1.5*pi+3*pr)/R+Y*(F-T*Ft)+binding,ne=R*Y/mu;
    const D dpdr=pi/R+Y*(2*d*Fd+d*d*Fdd),dpdt=pi/T+d*d*Fdt+4*pr/T;
    const D ur=-3*pr/(R*R)+Y*Y*(Fd-T*Fdt),cv=1.5*pi/(R*T)+12*pr/(R*T)-Y*T*Ftt;
    const bool maxwell=mode==DerivativeMode::maxwell;
    const D g3=maxwell?dpdt/(R*cv):(p/R-R*ur)/(T*cv),g1=R*dpdr/p+T*dpdt/p*g3;
    const D cp=maxwell?cv+T*dpdt*dpdt/(R*R*dpdr):cv+(p/(R*R)-ur)*dpdt/dpdr,ad=g3/g1;
    if(!(p.v>0.&&dpdr.v>0.&&cv.v>0.&&cp.v>0.&&g1.v>0.))return false;
    constexpr std::array<double Gas::*,7> fields{&Gas::p,&Gas::u,&Gas::ne,&Gas::ad,&Gas::cp,&Gas::dPdrho,&Gas::dPdT};
    const std::array<D,7> values{p,u,ne,ad,cp,dpdr,dpdt};out={};
    for(size_t k=0;k<fields.size();++k){const auto& v=values[k];if(!xad::finite(v))return false;auto f=fields[k];out[0].*f=v.d[0];out[1].*f=v.d[1];for(int j=0;j<NISO;++j)out[2+j].*f=(v.d[2]+ZNUC[j]*v.d[3])/A[j];}
    for(int j=0;j<NISO;++j)out[2+j].u+=binding_ev[j]*ev/(mu*A[j]);
    return true;
}

// Mixed high-T independent EOS. Keep the actual low-table interpolant and
// its response derivatives, using a four-coordinate stencil only on that
// leaf and the blend weights. The HELM branch and isotope moment chain
// are differentiated analytically; no complete Gas/residual perturbations.
bool blended_helm_newton_gradient(double rho,double t,const Mix& y,std::array<Gas,2+NISO>& out){
    const auto mode=derivative_mode();
    if(t<=1e7||thermodynamically_consistent_tables()||mode==DerivativeMode::finite_difference)return false;
    const double x=y[0],z=metal_fraction(y);
    const auto wb=effective_free_weight(rho,t,x,z,1.);
    if(!(wb.value>1e-7&&wb.value<1.-1e-7))return false;
    constexpr double ln10=2.302585092994046;
    using D=xad::Dual<7>;
    // lnT,lnrho,X,Z,ion moment,charge moment,binding energy
    double ions=0.,ye=0.,binding=0.;
    constexpr double binding_ev[NISO]={13.598,79.005,79.005,1030.1,1486.06,2043.81,3511.57,5450.89,7885.93,34621.5};
    for(int j=0;j<NISO;++j){ions+=y[j];ye+=ZNUC[j]*y[j];binding+=y[j]*binding_ev[j]*ev/mu;}
    if(!(ions>0.&&ye>0.))return false;
    const D R=D::variable(rho,1,rho),T=D::variable(t,0,t),I=D::variable(ions,4),Y=D::variable(ye,5),B=D::variable(binding,6),d=R*Y;
    HelmPotential f{};std::array<double,4> h3{};
    if(!helm_potential_third(d.v,t,f,h3))return false;
    auto leaf=[&](double v,double dd,double dt){D a(v);for(int j=0;j<7;++j)a.d[j]=dd*d.d[j]+dt*T.d[j];return a;};
    const D F=leaf(f.f,f.fd,f.ft),Fd=leaf(f.fd,f.fdd,f.fdt),Ft=leaf(f.ft,f.fdt,f.ftt),Fdd=leaf(f.fdd,h3[0],h3[1]),Fdt=leaf(f.fdt,h3[1],h3[2]),Ftt=leaf(f.ftt,h3[2],h3[3]);
    const D radp=rad*xad::pow(T,4)/3.,ip=R*I*kb*T/mu;
    const D ph=ip+d*d*Fd+radp,uh=(1.5*ip+3*radp)/R+Y*(F-T*Ft)+B,neh=R*Y/mu;
    const D prh=ip/R+Y*(2*d*Fd+d*d*Fdd),pth=ip/T+d*d*Fdt+4*radp/T;
    const D urh=-3*radp/(R*R)+Y*Y*(Fd-T*Fdt),cvh=1.5*ip/(R*T)+12*radp/(R*T)-Y*T*Ftt;
    using Values=std::array<double,10>;
    auto low_sample=[&](double rr,double tt,double xx,double zz,Values& v){
        if(!(rr>0.&&tt>1e7&&xx>=0.&&zz>=0.))return false;
        const auto w=effective_free_weight(rr,tt,xx,zz,1.);
        if(!(w.value>0.&&w.value<1.))return false;
        const double pr=rad*std::pow(tt,4)/3.;
        const auto a=free_eos_therm_derivatives(rr,tt,xx,zz);
        v={a.value.p+pr,a.value.u,a.value.ne*rr/mu,a.dpdrho,a.dpdt+4*pr/tt,a.dudrho,a.dudt,w.value,w.dq/(rr*ln10),(w.dt-2*w.dq)/(tt*ln10)};
        return std::all_of(v.begin(),v.end(),[](double a){return std::isfinite(a);});
    };
    std::array<D,10> lo{};Values center{};
    try{
        if(!low_sample(rho,t,x,z,center))return false;
        for(size_t k=0;k<lo.size();++k)lo[k].v=center[k];
        for(int j=0;j<4;++j){
            const double h=j<2?1e-5:std::max(1e-9,1e-5*std::max(j==2?x:z,1e-3));
            auto sample=[&](double delta,Values& v){return low_sample(j==1?rho*std::exp(delta):rho,j==0?t*std::exp(delta):t,j==2?x+delta:x,j==3?z+delta:z,v);};
            Values a{},b{};if(!sample(h,a)||!sample(-h,b))return false;
            for(size_t k=0;k<lo.size();++k)lo[k].d[j]=(a[k]-b[k])/(2*h);
        }
    }catch(const std::exception&){return false;}
    D w=lo[7];w.d[0]=(wb.dt-2*wb.dq)/ln10;w.d[1]=wb.dq/ln10;
    const D wr=lo[8],wt=lo[9];
    auto blend=[&](const D& a,const D& b){return (1-w)*a+w*b;};
    const D p=blend(ph,lo[0]),u=blend(uh,lo[1]),ne=blend(neh,lo[2]);
    const D pr=blend(prh,lo[3])+wr*(lo[0]-ph),pt=blend(pth,lo[4])+wt*(lo[0]-ph);
    const D ur=blend(urh,lo[5])+wr*(lo[1]-uh),cv=blend(cvh,lo[6])+wt*(lo[1]-uh);
    const bool maxwell=mode==DerivativeMode::maxwell;
    const D g3=maxwell?pt/(R*cv):(p/R-R*ur)/(T*cv),g1=R*pr/p+T*pt/p*g3;
    const D cp=maxwell?cv+T*pt*pt/(R*R*pr):cv+(p/(R*R)-ur)*pt/pr,ad=g3/g1;
    if(!(p.v>0.&&pr.v>0.&&cv.v>0.&&cp.v>0.&&g1.v>0.))return false;
    constexpr std::array<double Gas::*,7> fields{&Gas::p,&Gas::u,&Gas::ne,&Gas::ad,&Gas::cp,&Gas::dPdrho,&Gas::dPdT};
    const std::array<D,7> vals{p,u,ne,ad,cp,pr,pt};out={};
    for(size_t k=0;k<fields.size();++k){const auto& v=vals[k];if(!xad::finite(v))return false;const auto field=fields[k];out[0].*field=v.d[0];out[1].*field=v.d[1];
        for(int j=0;j<NISO;++j)out[2+j].*field=(j==0?v.d[2]:j>=3?v.d[3]:0.)+(v.d[4]+ZNUC[j]*v.d[5]+binding_ev[j]*ev/mu*v.d[6])/A[j];}
    return true;
}

void reset_eos_diagnostics(){
    stats.calls=0;stats.exact=0;stats.hits=0;stats.knots=0;stats.direct=0;stats.derived=0;stats.nanos=0;
    for(auto& n:stats.reason)n=0;
}
std::string eos_diagnostics(){
    if(!diagnostics_enabled())return {};
    const auto knots=stats.knots.load(std::memory_order_relaxed);
    const auto hits=stats.hits.load(std::memory_order_relaxed);
    std::ostringstream out;
    out<<"eos_calls="<<stats.calls<<"\neos_exact_cache_hits="<<stats.exact
       <<"\neos_thermo_hits="<<hits<<"\neos_thermo_knot_hits="<<knots
       <<"\neos_thermo_interpolated_hits="<<(hits>=knots?hits-knots:0)<<"\neos_direct="<<stats.direct
       <<"\neos_derive_calls="<<stats.derived<<"\neos_time_ns="<<stats.nanos
       <<"\neos_direct_outside="<<stats.reason[1]<<"\neos_direct_unavailable="<<stats.reason[2]
       <<"\neos_direct_incompatible="<<stats.reason[3]<<'\n';
    return out.str();
}
unsigned long long eos_derivative_fallbacks(){return derivative_fallbacks.load(std::memory_order_relaxed);}
static Gas evaluate_eos(double rho,double t,const Mix& y,EosStencil* scratch){
    const QueryTimer timing;
    // Newton repeatedly evaluates identical thermodynamic states while changing
    // face luminosity and radius. Only reuse exact input and composition matches.
    struct Entry {unsigned long long generation=0;double rho=0,t=0;Mix y{};Gas gas{};};
    static thread_local std::vector<Entry> cache(4096);
    const auto version=table_generation();
    const auto key=interp::coordinate_key(rho)^(interp::coordinate_key(t)>>1);
    auto& entry=cache[key%cache.size()];
    if(version && entry.generation==version && entry.rho==rho && entry.t==t && entry.y==y){
        if(timing.enabled)stats.exact.fetch_add(1,std::memory_order_relaxed);
        return entry.gas;
    }
    const auto finish=[&](const Gas& gas){
        entry={version,rho,t,y,gas};
        store_exact_thermo(rho,t,y,gas);
        return gas;
    };
    Gas exact{};
    if(lookup_exact_thermo(rho,t,y,exact)){
        if(timing.enabled)stats.exact.fetch_add(1,std::memory_order_relaxed);
        entry={version,rho,t,y,exact};
        return exact;
    }
    if(thermodynamically_consistent_tables()){
        record_direct(ResultMiss::incompatible);
        if(timing.enabled)stats.derived.fetch_add(1,std::memory_order_relaxed);
        auto gas=gas_from_potential(rho,t,consistent_potential(rho,t,y));return finish(gas);
    }
    const auto mode=derivative_mode();
    if(mode!=DerivativeMode::finite_difference){
        const double z=metal_fraction(y);
        if(scratch)for(const auto& candidate:scratch->entries)
            if(candidate.rho>0.&&candidate.rho==rho&&candidate.temperature==t&&candidate.hydrogen==y[0]&&candidate.metals==z)
                return finish(candidate.response);

        Gas result{};
        bool at_node=false;
        const auto miss=lookup_thermo_result(rho,t,y[0],z,result,at_node);
        if(miss==ResultMiss::none){
            if(timing.enabled){
                stats.hits.fetch_add(1,std::memory_order_relaxed);
                if(at_node)stats.knots.fetch_add(1,std::memory_order_relaxed);
            }
            return finish(result);
        }
        record_direct(miss);
        if(timing.enabled)stats.derived.fetch_add(1,std::memory_order_relaxed);
        bool composition_only=false;
        const auto d=independent_therm(rho,t,y,y[0],z,composition_only);
        const auto response=analytic_response(rho,t,d,mode==DerivativeMode::maxwell);
        if(valid_response(d,response)){
            auto gas=gas_from_response(rho,t,d,response);
            if(scratch&&composition_only){
                scratch->entries[scratch->next]={rho,t,y[0],z,gas};
                scratch->next=(scratch->next+1)%scratch->entries.size();
            }
            return finish(gas);
        }
        if(mode==DerivativeMode::strict)throw std::domain_error("Nonphysical analytic EOS response");
        derivative_fallbacks.fetch_add(1,std::memory_order_relaxed);
    }else record_direct(ResultMiss::incompatible);
    if(timing.enabled)stats.derived.fetch_add(1,std::memory_order_relaxed);
    auto g=therm(rho,t,y);
    // Central differences reduce directional bias. Near a table edge, fall
    // back to the available one-sided derivative rather than crossing the
    // EOS domain or amplifying an interpolation boundary.
    constexpr double d=1e-4;
    Therm gr_minus{},gr_plus{},gt_minus{},gt_plus{};
    bool have_rminus=false,have_rplus=false,have_tminus=false,have_tplus=false;
    try{gr_minus=therm(rho*(1-d),t,y);have_rminus=true;}catch(const std::domain_error&){}
    try{gr_plus =therm(rho*(1+d),t,y);have_rplus =true;}catch(const std::domain_error&){}
    try{gt_minus=therm(rho,t*(1-d),y);have_tminus=true;}catch(const std::domain_error&){}
    try{gt_plus =therm(rho,t*(1+d),y);have_tplus =true;}catch(const std::domain_error&){}
    auto derivative=[&](double minus,double plus,double center,double scale,
                        bool have_minus,bool have_plus){
        if(have_minus&&have_plus)return (plus-minus)/(2*d*scale);
        if(have_plus)return (plus-center)/(d*scale);
        if(have_minus)return (center-minus)/(d*scale);
        throw std::domain_error("Cannot evaluate EOS derivative inside table domain");
    };
    double pr=derivative(gr_minus.p,gr_plus.p,g.p,rho,have_rminus,have_rplus);
    double pt=derivative(gt_minus.p,gt_plus.p,g.p,t,have_tminus,have_tplus);
    double ur=derivative(gr_minus.u,gr_plus.u,g.u,rho,have_rminus,have_rplus);
    double cv=derivative(gt_minus.u,gt_plus.u,g.u,t,have_tminus,have_tplus);
    double gamma3=(g.p/rho-rho*ur)/(t*cv);
    Gas gas{g.p,g.u,g.ne,gamma3/(rho*pr/g.p+t*pt/g.p*gamma3),cv,cv+(g.p/(rho*rho)-ur)*pt/pr,pr,pt};
    gas.maxwell_defect=(rho*rho*ur+t*pt-g.p)/g.p;
    
    if (mode==DerivativeMode::maxwell) {

        if (!(pr > 0. && cv > 0.))
            throw std::domain_error(
                "Nonpositive EOS response coefficient");

        const double gamma3_minus_1 =
            pt/(rho*cv);

        const double gamma1 =
            rho*pr/g.p
            + t*pt/g.p*gamma3_minus_1;

        if (!(gamma1 > 0.))
            throw std::domain_error(
                "Invalid corrected Gamma1");

        gas.ad = gamma3_minus_1/gamma1;

        gas.cp =
            cv + t*pt*pt/(rho*rho*pr);
    }

    gas.gamma3_minus_one=mode==DerivativeMode::maxwell?pt/(rho*cv):gamma3;
    gas.gamma1=rho*pr/g.p+t*pt/g.p*gas.gamma3_minus_one;
    gas.chi_t=t*pt/g.p;gas.chi_rho=rho*pr/g.p;gas.delta=t*pt/(rho*pr);gas.dUdrho=ur;
    return finish(gas);
}
        
Gas eos(double rho,double t,const Mix& y){return evaluate_eos(rho,t,y,nullptr);}
Gas eos_stencil(double rho,double t,const Mix& y,EosStencil& scratch){return evaluate_eos(rho,t,y,&scratch);}

// Diagnostic entropy uses the same EOS mixture as P and e. The independent
// path reports interpolated table entropy, with no Maxwell constraint.
namespace {
double independent_entropy(double rho,double t,double x,double z,const Mix* y){
    constexpr double ln10=2.30258509299404568402;
    double wf=free_eos_weight(rho,t,x,z);
    double w=std::clamp((std::log10(t)-6.5)/.5,0.,1.);w=w*w*w*(10.+w*(-15.+6.*w));
    if(wf>0 && wf<1 && w<1 && !opal_available(rho,t,x,z))wf=1;
    double s=0;
    if(wf<1 && w<1)s=(1-w)*table_entropy(false,rho,t,x,z);
    if(wf<1 && w>0){
        if(!y)throw std::domain_error("Entropy depends on live isotope composition");
        const auto f=ideal_high_temperature(rho,t,*y);
        s+=w*((2*f.fq-f.ft)/(t*ln10)+4*rad*t*t*t/(3*rho));
    }
    return (1-wf)*s+(wf>0?wf*table_entropy(true,rho,t,x,z):0.);
}
}
double specific_entropy(double rho,double t,const Mix& y){
    constexpr double ln10=2.30258509299404568402;
    if(thermodynamically_consistent_tables()){
        const auto f=consistent_potential(rho,t,y);
        return (2*f.fq-f.ft)/(t*ln10);
    }
    const double z=metal_fraction(y);
    std::array<double,3> node;
    if(table_detail::lookup_entropy_result(rho,t,y[0],z,node))return node[0];
    return independent_entropy(rho,t,y[0],z,&y);
}
namespace {
EntropyResponse potential_entropy(double rho,double t,const TablePotential& f){
    constexpr double ln10=2.30258509299404568402;
    const double s=(2*f.fq-f.ft)/(t*ln10);
    return {s,((4*f.fqt-4*f.fqq-f.ftt)/(t*ln10*ln10)-s)/t,
              (2*f.fqq-f.fqt)/(rho*t*ln10*ln10)};
}
EntropyResponse entropy_mix(double rho,double t,double x,double z,const Mix* y){
    constexpr double ln10=2.30258509299404568402;
    const double lt=std::log10(t);
    auto w=transition(lt,6.5,7.);
    auto wf=independent_free_weight(rho,t,x,z);
    wf.value=free_eos_weight(rho,t,x,z);
    if(wf.value>0&&wf.value<1&&w.value<1&&!opal_available(rho,t,x,z))
        wf={1,0,0,0,0,0};
    auto blend=[](const EntropyResponse& a,const EntropyResponse& b,double weight,double wt,double wr){
        const double ds=b.s-a.s;
        return EntropyResponse{a.s+weight*ds,
            (1-weight)*a.dSdT+weight*b.dSdT+wt*ds,
            (1-weight)*a.dSdrho+weight*b.dSdrho+wr*ds};
    };
    if(wf.value>=1)return table_entropy_response(true,rho,t,x,z);
    auto hot=[&](){
        if(!y)throw std::domain_error("Entropy depends on live isotope composition");
        auto a=potential_entropy(rho,t,ideal_high_temperature(rho,t,*y));
        const double sr=4*rad*t*t*t/(3*rho);
        return EntropyResponse{a.s+sr,a.dSdT+3*sr/t,a.dSdrho-sr/rho};
    };
    EntropyResponse a;
    if(w.value<=0)a=table_entropy_response(false,rho,t,x,z);
    else if(w.value>=1)a=hot();
    else a=blend(table_entropy_response(false,rho,t,x,z),hot(),w.value,w.dt/(t*ln10),0.);
    if(wf.value>0)
        a=blend(a,table_entropy_response(true,rho,t,x,z),wf.value,
                (wf.dt-2*wf.dq)/(t*ln10),wf.dq/(rho*ln10));
    return a;
}
}

namespace table_detail {
std::array<double,3> sample_entropy_result(double rho,double t,double x,double z){
    const auto e=entropy_mix(rho,t,x,z,nullptr);
    return {independent_entropy(rho,t,x,z,nullptr),e.dSdT,e.dSdrho};
}
}
std::array<double,2> specific_entropy_partials(double rho,double t,const Mix& y){
    const double z=metal_fraction(y);
    std::array<double,3> node;
    if(table_detail::lookup_entropy_result(rho,t,y[0],z,node))return {node[1],node[2]};
    const auto e=thermodynamically_consistent_tables()
        ?potential_entropy(rho,t,consistent_potential(rho,t,y))
        :entropy_mix(rho,t,y[0],z,&y);
    return {e.dSdT,e.dSdrho};
}
double density_at_PT(double p,double t,const Mix& y){
    if(!(t>0 && p>rad*std::pow(t,4)/3))throw std::domain_error("target P below radiation floor");
    const bool consistent=thermodynamically_consistent_tables();
    const bool use_result=derivative_mode()!=DerivativeMode::finite_difference;
    const double z=metal_fraction(y);
    auto pressure=[&](double rho){
        if(consistent)return eos(rho,t,y).p;
        Gas stored{};
        bool at_node=false;
        if(use_result&&lookup_thermo_result(rho,t,y[0],z,stored,at_node)==ResultMiss::none)
            return stored.p;
        return therm(rho,t,y).p;
    };
    double lo=0,hi=0;
    bool lower=false,upper=false;
    for(int j=-140;j<=60;j++){
        double lr=.5*j;
        try{
            double trial=pressure(std::exp(lr));
            if(trial<=p){lo=lr;lower=true;}
            if(trial>=p && lower){hi=lr;upper=true;break;}
        }catch(const std::domain_error&){}
    }
    if(!upper)throw std::domain_error("Pressure outside tabulated EOS bracket");
    for(int i=0;i<70;i++){
        double mid=(lo+hi)/2;
        double trial=pressure(std::exp(mid));
        if(trial>p)hi=mid;else lo=mid;
    }
    return std::exp((lo+hi)/2);
}
}
