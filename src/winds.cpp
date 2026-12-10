#include "winds.hpp"
#include "presets.hpp"
#include "wind_grids.hpp"
#include <algorithm>
#include <cmath>
#include <iterator>
#include <stdexcept>

namespace star::preset {
namespace {
constexpr double G=6.67430e-8, Ms=1.98847e33, Ls=3.828e33, c=2.99792458e10;
constexpr double pi=3.14159265358979323846;
double lerp(double a,double b,double x){return a+(b-a)*x;}
double pow10(double x){return std::pow(10.,x);}
double edge(double x,double lo,double hi,double margin){
    return smooth((x-lo)/margin)*smooth((hi-x)/margin);
}
struct Rate {double value=0., coverage=0.;};

double cs11(double m,double r,double l,double period,double fe){
    // Cranmer & Saar (2011), author BOREAS algorithm and published coefficients.
    constexpr double g0=6.6732e-8, ms=1.989e33, rs=6.96e10, ls=3.826e33;
    static constexpr double boltz=1.380622e-16,mh=1.67333e-24;
    constexpr double theta=.333, solar_t=5770.2;
    constexpr double c0[]={-9.0329342,-8.8057005,-8.6187019,-8.5343736,-8.5792239,
        -8.6915425,-8.8033701,-8.8791533,-8.9288180,-8.9604793,-8.9954977,-9.0593624,
        -9.1566287,-9.2743908,-9.4120161,-9.5781877,-9.7290674,-9.8972636};
    constexpr double c1[]={.78081830,.68284416,.60471646,.56629124,.57113263,.59584083,
        .61352883,.61218030,.59646729,.57949132,.56963417,.57219919,.58595944,.60671743,
        .63103575,.65574884,.67753323,.69808401};
    const double radius=r*rs, area=4.*pi*radius*radius;
    const double t=std::pow(l*ls/(area*5.66961e-5),.25), grav=g0*m*ms/(radius*radius);
    const double logg=std::log10(grav), gs=g0*ms/(rs*rs), vesc2=2.*grav*radius, vesc=std::sqrt(vesc2);
    auto turnover=[](double t){return 314.241*std::exp(-t/1952.5-std::pow(t/6250.,18.))+.002;};
    const double rossby=(period/25.3)*turnover(solar_t)/(turnover(t)*std::pow(std::max(1.,gs/grav),.18));
    const double f=std::max(1e-4,.5/std::pow(1.+std::pow(rossby/.16,2.6),1.3));
    const double i=(t-2500.)*17./3500.;
    const int cell=static_cast<int>(std::clamp(i,0.,16.));
    const double rho=pow10(lerp(c0[cell],c0[cell+1],i-cell)+logg*lerp(c1[cell],c1[cell+1],i-cell));
    auto thermal=[](double t){return boltz*t/((1.75+.5*std::tanh((3500.-t)/600.))*mh);};
    const double b=1.13*std::sqrt(8.*pi*rho*thermal(t));
    const double ratio=t/(5624.+600.2*logg);
    const double wave=std::max(1e-10,std::exp(22.468-.0871*logg+
        (6.774+.5057*logg)*std::log(ratio)-std::pow(ratio,25.)));
    const double va=b/std::sqrt(4.*pi*rho), v=std::sqrt(wave/(rho*va));
    const double heating=.5*rho*v*v*v/(3e7*(thermal(t)/grav)/(thermal(solar_t)/gs));
    const double ftr=std::pow(f,theta), btr=b*f/ftr;
    const double cooling=7.4e-23+4.2e-22*std::pow(fe,1.13);
    double reflect=.5,trho=0.,vatr=0.,trheat=0.;
    for(int k=0;k<50;++k){
        const double quench=std::sqrt(2.)*reflect*(1.+reflect)/std::pow(1.+reflect*reflect,1.5);
        trho=std::pow(quench*heating*mh*mh/(std::pow(rho,.25)*cooling),4./7.)*
             std::pow(f,2.*(1.-theta)/7.);
        trheat=heating*quench*std::pow(trho/rho,.25)*std::sqrt(btr/b);
        vatr=btr/std::sqrt(4.*pi*trho);
        reflect=std::isinf(vatr)?1.:std::abs((vatr-vesc)/(vatr+vesc));
    }
    const double energy=std::min(.5*trheat*radius,wave*f/ftr);
    const double conduction=2.*trho*boltz*2.e5/mh*1.4e6*std::sqrt(cooling/4.94e-22);
    const double hot=area*ftr*(energy-std::min(.9*energy,conduction))/vesc2;
    const double mach=trho>0.?hot/(trho*area*ftr*vatr):0.;
    const double rc=1.75*radius/(1.+v*v/vesc2), u=std::sqrt(g0*m*ms/(2.*rc));
    const double bc=b*std::pow(radius/rc,2.)*f, ac=4.*pi*rc*rc, action=wave*area*f;
    double rhoc=4.*pi*std::pow(action/(4.*u*u*bc*ac),2.);
    for(int k=0;k<50;++k){
        const double vac=bc/std::sqrt(4.*pi*rhoc), ma=u/vac;
        rhoc=action*(1.+3.*ma)/(4.*u*u*vac*ac*std::pow(1.+ma,3.));
    }
    return (rhoc*u*ac+hot*std::exp(-4.*mach*mach))/6.30276e25;
}

Rate vink21(double m,double logl,double t,double z){
    // Interpolate the published model sequences in log Z and temperature.
    // At a missing corner use only bracketing nodes in the corresponding sequence.
    constexpr double masses[]={20.,30.,60.}, lights[]={5.,5.5,6.};
    constexpr double metallicities[]={1./33.,.1,1./3.,1.,3.};
    if(!(z>0.))return {};
    const double coverage=edge(m,18.,62.,2.)*edge(t,11000.,46500.,1500.)*
        edge(std::log10(z),std::log10(metallicities[0])-.08,std::log10(3.)+.08,.08);
    if(coverage==0.)return {};
    m=std::clamp(m,20.,60.);
    t=std::clamp(t,12500.,45000.);
    z=std::clamp(z,metallicities[0],3.);
    const int i=m<=30.?0:1;
    const double w=std::log(m/masses[i])/std::log(masses[i+1]/masses[i]);
    const auto upper=std::lower_bound(std::begin(metallicities),std::end(metallicities),z);
    const size_t iz=upper==std::begin(metallicities)?0:size_t(upper-std::begin(metallicities))-1;
    const double wz=std::log(z/metallicities[iz])/std::log(metallicities[iz+1]/metallicities[iz]);
    double normalized=0.,used=0.;
    for(int im=0;im<2;++im)for(int j=0;j<2;++j){
        const double weight=(im?w:1.-w)*(j?wz:1.-wz);
        if(weight<=0.)continue;
        const Vink21Node* lo=nullptr;
        const Vink21Node* hi=nullptr;
        for(const auto& node:vink21_nodes)
            if(node.mass==masses[i+im]&&node.z_ratio==metallicities[iz+j]){
                if(node.temperature<=t&&(!lo||node.temperature>lo->temperature))lo=&node;
                if(node.temperature>=t&&(!hi||node.temperature<hi->temperature))hi=&node;
            }
        if(!lo&&!hi)continue;
        double available=1.,log_rate=0.;
        if(lo&&hi){
            log_rate=lo==hi?lo->log_rate:lerp(lo->log_rate,hi->log_rate,
                (t-lo->temperature)/(hi->temperature-lo->temperature));
        }else{
            const auto& end=lo?*lo:*hi;
            available=1.-smooth(std::abs(t-end.temperature)/1500.);
            log_rate=end.log_rate;
        }
        used+=weight*available;
        normalized+=weight*available*log_rate;
    }
    const double luminosity_weight=1.-smooth(std::abs(logl-lerp(lights[i],lights[i+1],w))/.25);
    return used>0.?Rate{pow10(normalized/used),std::min(1.,used)*coverage*luminosity_weight}:Rate{};

}

Rate prescription(WindScheme wind,const WindState& s,double fe,double period,double eta){
    const double m=s.mass,l=s.luminosity,r=s.radius,t=s.temperature,x=s.surface_h;
    const double ll=std::log10(l),lt=std::log10(t);
    const double z=s.initial_z/.02;
    const double ge=.2*(1.+x)*l*Ls/(4.*pi*c*G*m*Ms);
    const double reimers=4e-13*l*r/m;
    switch(wind){
    case WindScheme::legacy: return {};
    case WindScheme::off: return {0.,1.};
    case WindScheme::reimers: return {eta*reimers,1.};
    case WindScheme::blocker: return {eta*reimers*4.83e-9*std::pow(m,-2.1)*std::pow(l,2.7),1.};
    case WindScheme::nieuwenhuijzen:
        return {pow10(-14.02+1.24*ll+.16*std::log10(m)+.81*std::log10(r)),1.};
    case WindScheme::vanloon:
        return {pow10(-5.65+1.05*(ll-4.)-6.3*std::log10(t/3500.)),
                (1.-smooth((s.carbon_to_oxygen-.9)/.1))*edge(t,2200.,4200.,300.)};
    case WindScheme::dejager: {
        // Published Table VI coefficients, in the positive -log10 convention.
        constexpr double a[6][6]={{6.34916,-5.04240,-.83426,-1.13925,-.12202,0.},
            {3.41678,.15629,2.96244,.33659,.57576},{-1.08683,.41952,-1.37272,-1.07493},
            {.13095,-.09825,.13025},{.22427,.46591},{.11968}};
        const double tx=(lt-4.05)/.75, lx=(ll-4.6)/2.1;
        if(std::abs(tx)>=1.||std::abs(lx)>=1.)return {};
        double sum=0.;
        for(int i=0;i<6;++i)for(int j=0;j<6-i;++j)
            sum+=a[i][j]*std::cos(i*std::acos(tx))*std::cos(j*std::acos(lx));
        return {pow10(-sum),edge(tx,-1.,1.,.05)*edge(lx,-1.,1.,.05)};
    }
    case WindScheme::vw93: {
        const double period=pow10(-2.07-.94*std::log10(m)+1.94*std::log10(r));
        const double velocity=std::clamp(-13.5+.056*period,3.,15.);
        const double momentum=l*Ls/(c*velocity*1e5)*31557600./Ms;
        const double pulsation=pow10(std::min(0.,-11.4+.0125*(period-100.*std::max(0.,m-2.5))));
        return {std::min(pulsation,momentum),1.};
    }
    case WindScheme::vink01: {
        if(z==0.)return {0.,1.};
        if(z<0.||t<12500.||t>50000.)return {};
        const double lz=std::log10(z), logm=std::log10(m/30.), theta=std::log10(t/40000.);
        const double jump=std::clamp(1000.*(61.2+2.59*(-13.636+.889*lz)),22500.,27500.);
        const double high=pow10(-6.697+2.194*(ll-5.)-1.313*logm-1.226*(std::log10(1.3)+.13*lz)
            +.933*theta-10.92*theta*theta+.85*lz);
        const double low=pow10(-6.688+2.210*(ll-5.)-1.339*logm-1.601*(std::log10(.65)+.13*lz)
            +1.07*std::log10(t/20000.)+.85*lz);
        return {blend(low,high,(t-jump+100.)/200.),edge(t,12500.,50000.,1000.)};
    }
    case WindScheme::vink25:
        return {pow10(-3.92)*std::pow(ge,4.27)*std::pow(fe,.86),
                smooth((t-10000.)/2000.)*edge(ge,0.,1.,.02)};
    case WindScheme::vink21: return vink21(m,ll,t,z);
    case WindScheme::vink11: {
        const double coverage=edge(m,40.,300.,5.)*edge(ge,.40,.95,.025)*
            (1.-smooth(std::abs(t-50000.)/5000.))*(1.-smooth(std::abs(z-1.)/.15));
        if(coverage==0.)return {};
        double sum=0.,weights=0.;
        for(const auto& point:vink11_nodes){
            const double distance=std::hypot(std::log(m/point.mass),3.*(ge-point.gamma));
            if(distance<1e-10)return {pow10(point.log_rate),coverage};
            const double weight=1./(distance*distance*distance*distance);
            weights+=weight;
            sum+=weight*point.log_rate;
        }
        return {pow10(sum/weights),coverage};
    }
    case WindScheme::grafener: {
        const double ts=s.wr_temperature;
        if(!(fe>0.)||ts<30000.||ts>70000.)return {};
        const double zlog=std::log10(fe), g0=.326-.301*zlog-.045*zlog*zlog;
        const double beta=1.727+.250*zlog;
        if(ge<=g0||beta<=0.)return {};
        return {pow10(10.046+beta*std::log10(ge-g0)-3.5*std::log10(ts)+.42*ll-.45*x),
                edge(ts,30000.,70000.,3000.)*smooth((ge-g0)/.02)*edge(zlog,-3.,std::log10(2.),.1)*edge(ge,0.,1.,.02)};
    }
    case WindScheme::kudritzki: {
        if(!(z>0.)||t<40000.||t>60000.||ll<6.30||ll>6.91)return {};
        // Kudritzki (2002), equations 58–60 and Table 3, ordered by T.
        constexpr double p[3][3][3]={
            {{-4.45,.35,-.80},{-11.75,3.65,0.},{-5.20,.93,.85}},
            {{-3.85,-.05,-.60},{-10.35,3.25,0.},{-4.85,.50,1.}},
            {{-3.40,-.40,-.65},{-8.00,-1.20,2.15},{-5.99,1.,1.50}}};
        const int i=t<=50000.?0:1;
        const double w=(t-(40000.+i*10000.))/10000., a=ll-6.;
        double y[3];
        for(int j=0;j<3;++j){
            auto q=[&](int k){return p[k][j][0]+a*(p[k][j][1]+a*p[k][j][2]);};
            y[j]=lerp(q(i),q(i+1),w);
        }
        const double lz=std::log10(z), coverage=edge(t,40000.,60000.,2000.)*
            edge(ll,6.30,6.91,.05)*edge(lz,-4.,0.,.12);
        if(coverage==0.||y[0]>=0.)return {};
        const double argument=(lz-y[0])/(-y[0]);
        return {argument>0.?pow10(y[1]+(y[2]-y[1])*std::sqrt(argument)):0.,
                coverage*smooth(argument/.05)};
    }
    case WindScheme::cs11: {
        if(!(period>0.)||!(fe>0.))return {};
        const double grav=6.6732e-8*m*1.989e33/std::pow(r*6.96e10,2.);
        const double coverage=edge(t,1500.,12000.,400.)*edge(std::log10(grav),-4.,7.,.2)*
            edge(ll,-4.,6.,.2)*edge(std::log10(m),-3.,2.,.1)*edge(std::log10(fe),-5.,2.,.1);
        return coverage>0.?Rate{cs11(m,r,l,period,fe),coverage}:Rate{};
    }
    }
    return {};
}
}

double configured_wind(const WindControls& control,const WindState& s){
    const double legacy=wind(s.initial_mass,s.mass,s.luminosity,s.radius,s.temperature,s.initial_z,
        s.surface_h,s.surface_he,s.center_h,s.center_he,s.opacity_gamma);
    if(!control.active())return legacy;
    if(!(s.mass>0.&&s.luminosity>0.&&s.radius>0.&&s.temperature>0.))return 0.;
    const double fe=control.fe_ratio>=0.?control.fe_ratio:s.initial_z/.02;
    const double period=control.rotation_days>0.?control.rotation_days:s.rotation_days;
    const double hot=smooth((s.temperature-control.hot_start)/(control.hot_end-control.hot_start));
    const double rich=smooth((s.surface_h-control.poor_h)/(control.rich_h-control.poor_h));
    const double he_shell=std::max(0.,s.he_power-s.central_he_power);
    const double agb=smooth(s.co_core_fraction/.02)*(1.-smooth(s.center_he/.01));
    const double shell=smooth(std::max(s.h_power,agb*he_shell)/(.01*s.luminosity))*
                       (1.-smooth((s.center_h-1e-4)/9e-4));
    const double low=(1.-hot)*shell;
    const double weights[]={low*(1.-agb),low*agb,hot*(1.-rich),hot*rich};
    double result=legacy*(1.-hot-low);
    for(size_t i=0;i<control.slots.size();++i){
        if(weights[i]<=0.)continue;
        const auto& slot=control.slots[i];
        if(slot.scaling_factor==0.)continue;
        const auto raw=prescription(slot.scheme,s,fe,period,slot.eta_factor);
        if(raw.coverage>0.&&(!std::isfinite(raw.value)||raw.value<0.))
            throw std::domain_error("Configured stellar wind produced an invalid mass-loss rate");
        result+=weights[i]*slot.scaling_factor*lerp(legacy,raw.value,raw.coverage);
    }
    return result;
}
}
