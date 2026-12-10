#pragma once
#include "accurate_sum.hpp"
#include <cmath>
namespace star::numerics {
// Use a portable double-double accumulator for signed first-law terms.
// No assumption that long double has more than binary64 precision (MSVC).
struct FirstLawAudit {
    beta1::DD source,local,absolute_sources,mechanical;
    void add(double dm,double lout,double lin,double pp,double cn,double he,
             double heavy,double neutrino,double grav,double local_grav) {
        beta1::DD eps;
        for(double v:{pp,cn,he,heavy,-neutrino,grav})eps+=beta1::DD(v);
        const auto power=beta1::DD(dm)*eps;
        source+=power;
        local+=beta1::DD(std::abs((beta1::DD(lout)-beta1::DD(lin)-power).value()));
        absolute_sources+=beta1::DD::product(dm,std::abs(eps.value())+std::abs(grav));
        mechanical+=beta1::DD::product(dm,std::abs(grav-local_grav));
    }
    double defect(double surface)const{return (beta1::DD(surface)-source).value();}
};
struct TotalEnergyAudit {
    beta1::DD delta,raw_delta,nuclear,neutrino;
    template<class T> void add_delta(double dm,T du){delta+=beta1::DD(dm)*split_dd(du);}
    template<class T> void add_raw(double dm,T du){raw_delta+=beta1::DD(dm)*split_dd(du);}
    void add_nuclear(double dm,double pp,double cn,double he,double heavy,double neu){
        beta1::DD eps;
        for(double v:{pp,cn,he,heavy})eps+=beta1::DD(v);
        nuclear+=beta1::DD(dm)*eps;
        neutrino+=beta1::DD::product(dm,neu);
    }
    template<class T> beta1::DD closure(double dt,double lum,T work,bool raw=false)const{
        return (raw?raw_delta:delta)/beta1::DD(dt)+beta1::DD(lum)+split_dd(work)-nuclear+neutrino;
    }
};
}
