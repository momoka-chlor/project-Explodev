#pragma once

#include <algorithm>
#include <cmath>

namespace star::mesh {

// Constant coefficient is relative to the parent cell average. In local
// coordinates z in [-1/2, 1/2], both basis functions integrate to zero.
struct Profile {
    double linear=0., quadratic=0.;

    double average_perturbation(double lo,double hi) const {
        return .5*(lo+hi)*linear+
            ((lo*lo+lo*hi+hi*hi)/3.-1./12.)*quadratic;
    }

    double bound(double lower,double upper) const {
        double factor=1.;
        auto inspect=[&](double z){
            const double offset=z*linear+(z*z-1./12.)*quadratic;
            if(offset>upper)factor=std::min(factor,upper/offset);
            if(offset<lower)factor=std::min(factor,lower/offset);
        };
        inspect(-.5);inspect(.5);
        if(quadratic!=0.){
            const double turn=-.5*linear/quadratic;
            if(turn>-.5&&turn<.5)inspect(turn);
        }
        return std::clamp(factor,0.,1.);
    }

    void scale(double factor){linear*=factor;quadratic*=factor;}
};

inline Profile reconstruction(double a,double b,double c,double left_width,double right_width) {
    if(!((b>a&&c>b)||(b<a&&c<b)))return {};
    // Solve for coefficients using the integrals in the neighbouring cells.
    const double l=-.5*(1.+left_width),r=.5*(1.+right_width);
    const double ll=l*l+(left_width*left_width-1.)/12.;
    const double rr=r*r+(right_width*right_width-1.)/12.;
    const double det=l*rr-r*ll;
    if(!std::isfinite(det)||det==0.)return {};
    Profile p{((a-b)*rr-(c-b)*ll)/det,(l*(c-b)-r*(a-b))/det};
    p.scale(p.bound(std::min(a,c)-b,std::max(a,c)-b));
    return p;
}

}
