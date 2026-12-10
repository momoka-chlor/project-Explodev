#include "presets.hpp"
namespace star::preset {
double wind(double m0,double m,double l,double r,double T,double Z,double X,double Y,double hc,double hec,double gamma){
    if(!(m>0&&l>0&&r>0&&T>0))return 0;
    const double re=4e-13*reimers_eta*l*r/m;
    const double bl=4e-13*blocker_eta*l*r/m*4.83e-9*std::pow(m,-2.1)*std::pow(l,2.7);
    const double z=std::max(Z/0.019,1e-10),lz=std::log10(z),ll=std::log10(l/1e5),lm=std::log10(m/30);
    const double t=std::clamp(T,12500.,50000.),th=std::log10(t/40000.);
    double vh=std::pow(10.,-6.697+2.194*ll-1.313*lm-1.226*std::log10(1.3*std::pow(z,.13))+.933*th-10.92*th*th+.85*lz);
    double vc=std::pow(10.,-6.688+2.210*ll-1.339*lm-1.601*std::log10(.65*std::pow(z,.13))+1.07*std::log10(t/20000.)+.85*lz);
    double jump=std::clamp(1000*(61.2+2.59*(-13.636+.889*lz)),22500.,27500.);
    double hot=m0<2.5?re:blend(vc,vh,(T-jump+100)/200);
    // For >=12 Msun the requested cool prescription is unspecified: de Jager fallback.
    double cold=m0<12?blend(bl,re,(hec-.0005)/.001):std::pow(10.,1.769*std::log10(l)-1.676*std::log10(T)-8.158);
    if(hc>.001 && m0<12)cold=re;
    double rate=blend(cold,hot,(T-8000)/4000);
    // Grafener & Hamann 2008: WNL fit, use electron Eddington ratio, not total opacity.
    double ge=0.2*(1+X)*l*3.828e33/(4*3.141592653589793*2.99792458e10*6.67430e-8*m*1.98847e33);
    double lzg=std::log10(std::max(Z/.02,1e-10));
    double g0=.326-.301*lzg-.045*lzg*lzg, beta=1.727+.250*lzg;
    double wr=ge>g0?std::pow(10.,10.046+beta*std::log10(ge-g0)-3.5*std::log10(T)+.42*std::log10(l)-.45*X):0;
    if(ge>g0 && beta>0 && Z>0)rate=blend(rate,wr, smooth((T-10000)/10000)*smooth((Y-.68)/.04)*smooth((ge-g0)/.02));
    return std::max(0.,rate*wind_boost(gamma));
}
}
