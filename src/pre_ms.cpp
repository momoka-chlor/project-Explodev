#include "pre_ms.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
namespace star {
MLTResult cox_mlt(
    double radgrad,
    const Gas& gas,
    double rho,
    double t,
    double kap,
    double g,
    double r,
    double alpha, double ledoux, bool validation_only, double face_scale_height
) {
    MLTResult result{radgrad, 0., 0., 0.};

    if (radgrad <= gas.ad + ledoux)
        return result;

    if (!(rho > 0. &&
          t > 0. &&
          kap > 0. &&
          g > 0. &&
          gas.p > 0. &&
          gas.cp > 0. &&
          gas.dPdrho > 0. &&
          gas.dPdT > 0.))
        throw std::domain_error(
            "Invalid Cox MLT thermodynamic state"
        );

    const double hp = face_scale_height>0.?face_scale_height:gas.p / (rho * g);
    const double len = std::min(alpha * hp, r);

    if (!(len > 0.))
        return result;

    const double delta_T =
        t * gas.dPdT / (rho * gas.dPdrho);

    const double vf =
        len * std::sqrt(g * delta_T / (8. * hp));

    const double U =
        3. * rad * c * t * t * t
        / (gas.cp * rho * rho * kap * len * len)
        * std::sqrt(8. * hp / (g * delta_T));

    if (!(U > 0.) || !std::isfinite(U))
        throw std::domain_error(
            "Invalid Cox MLT efficiency"
        );

    // All throwing state/efficiency checks have been performed above.
    // The coupled solver may defer the unused center gradient, not face MLT.
    if(validation_only)return result;
    const double excess = radgrad - gas.ad - ledoux;
    const double cubic = 9. / (8. * U);

    const double scale = std::min({
        std::sqrt(excess),
        excess / (2. * U),
        std::cbrt(excess / cubic)
    });

    if (!(scale > 0.) || !std::isfinite(scale))
        return result;

    const double a =
        (cubic * scale) * scale * scale / excess;

    const double b =
        scale * scale / excess;

    const double d =
        2. * U * scale / excess;

    double lo = 0.;
    double hi = 1.;
    double z = 1.;

    // Safeguarded Newton iteration.
    for (int k = 0; k < 32; ++k) {
        const double f =
            ((a*z + b)*z + d)*z - 1.;

        if (std::abs(f) < 1e-13)
            break;

        if (f > 0.)
            hi = z;
        else
            lo = z;

        const double derivative =
            (3.*a*z + 2.*b)*z + d;

        double next = z - f / derivative;

        if (!(next > lo && next < hi))
            next = .5 * (lo + hi);

        z = next;
    }

    const double x = scale * z;

    // The cubic encodes grad_rad-grad = (9/8U)*x^3.
    // With a composition gradient the available excess is grad_rad-grad_L.
    // Stabilizing composition gradients use the Ledoux-limit closure;
    // destabilizing composition retains the existing signed heat flux.
    // In efficient convection radgrad and convective flux can both be enormous.
    // Use the equivalent positive small terms of the cubic, not their difference.
    const double convective_excess=x*x+2.*U*x;
    result.grad=ledoux>0.?gas.ad+ledoux+convective_excess:gas.ad+(convective_excess/excess)*(radgrad-gas.ad);

    result.velocity = vf * x;
    result.diffusion = len * result.velocity / 3.;
    result.efficiency = x / (2.*U);

    return result;
}

double transport_gradient(
    double radgrad,
    const Gas& gas,
    double rho,
    double t,
    double kap,
    double g,
    double r,
    double alpha, double ledoux
) {
    return cox_mlt(
        radgrad, gas, rho, t,
        kap, g, r, alpha, ledoux
    ).grad;
}

namespace {
using V=std::array<double,3>; // ln m, ln T, ln rho
struct Shot{std::vector<PMSPoint> p; double m;};
Shot integrate(double mass,double tc,double dc,double L,double alpha,const Mix& y,bool store,const std::function<bool()>& cancelled){
    double r=std::cbrt(3e-9*mass/(4*pi*dc));
    V v{std::log(1e-9*mass),std::log(tc),std::log(dc)};
    Shot result{{},0};
    auto point=[](double lr,const V& s){return PMSPoint{std::exp(s[0]),std::exp(lr),std::exp(s[1]),std::exp(s[2])};};
    auto rhs=[&](double lr,const V& s){
        auto z=point(lr,s);auto gas=eos(z.rho,z.t,y);
        double kap=opacity(z.rho,z.t,gas.ne,y),g=G*z.m/(z.r*z.r);
        double gr=3*kap*(L/mass)*gas.p/(16*pi*rad*c*G*std::pow(z.t,4));
        double dp=-g*z.r*z.rho/gas.p;
        double dT=transport_gradient(gr,gas,z.rho,z.t,kap,g,z.r,alpha)*dp;
        double drho=(gas.p*dp-z.t*gas.dPdT*dT)/(z.rho*gas.dPdrho);
        V out{4*pi*z.r*z.r*z.r*z.rho/z.m,dT,drho};
        for(double d:out)if(!std::isfinite(d))throw std::runtime_error("nonfinite PMS derivative");
        return out;
    };
    double lr=std::log(r);
    for(int k=0;k<20000;k++){
        if(cancelled && cancelled())throw std::runtime_error("user stopped");
        auto z=point(lr,v);auto gas=eos(z.rho,z.t,y);
        if(store)result.p.push_back(z);
        if(z.t<=std::pow(10.,3.7)||gas.p<=std::pow(10.,3.5)||z.m>=4*mass){result.m=z.m;return result;}
        auto a=rhs(lr,v);double h=.025;
        for(double d:a)h=std::min(h,.035/std::max(1e-12,std::abs(d)));
        // Explicit midpoint integration with limits on fractional state changes.
        V mid;for(int j=0;j<3;j++)mid[j]=v[j]+.5*h*a[j];
        auto b=rhs(lr+.5*h,mid);
        for(int j=0;j<3;j++)v[j]+=h*b[j];
        lr+=h;
    }
    throw std::runtime_error("PMS radial integration limit");
}
}
PMSSeed build_pre_ms(double mass,double alpha,const Mix& y,double tc,const std::function<bool()>& cancelled,bool gravity_mlt){
    if(!(tc>0 && std::isfinite(tc)))throw std::domain_error("Invalid PMS central temperature");
    double x=std::log10(mass/Ms),ll=x<=0?.5:x<=.5?.5+4*x:x<=1?3+3*(x-.5):4.5+2.5*(x-1);
    double L=Ls*std::pow(10.,ll);
    double particles=0;
    for(int i=0;i<NISO;i++)particles+=y[i]*(1+ZNUC[i]);
    // n=3/2 Lane-Emden seed, xi1=3.65375 and -xi1^2 theta_prime=2.71406.
    double radius=.53849*G*mass*mu/(particles*kb*tc);
    if(gravity_mlt) alpha=gravity_mlt_alpha(std::log10(G*mass/(radius*radius)));
    double R=radius/Rs;
    // Initial contraction luminosity guess. Discrete relaxation fits its normalization.
    L=std::max(L,4*pi*std::pow(R*Rs,2)*5.670374419e-5*std::pow(3000.,4));
    double guess=std::log(5.9907*3*mass/(4*pi*radius*radius*radius));
    auto shoot=[&](double logd){return integrate(mass,tc,std::exp(logd),L,alpha,y,false,cancelled).m/mass-1;};
    double lo=guess,hi=guess,fl=shoot(lo),fh=fl;
    for(int k=0;k<32 && fl*fh>=0;k++){
        lo-=.5;hi+=.5;fl=shoot(lo);fh=shoot(hi);
    }
    if(fl*fh>=0)throw std::runtime_error("PMS central density could not bracket target mass");
    for(int k=0;k<40;k++){
        double mid=.5*(lo+hi),fm=shoot(mid);
        if(std::abs(fm)<2e-4){lo=hi=mid;break;}
        if(fm*fl>0){lo=mid;fl=fm;}else{hi=mid;fh=fm;}
    }
    double dc=std::exp(.5*(lo+hi));auto s=integrate(mass,tc,dc,L,alpha,y,true,cancelled);
    if(std::abs(s.m/mass-1)>1e-3)throw std::runtime_error("PMS mass shooting did not converge");
    return {std::move(s.p),L,dc,tc};
}
}
