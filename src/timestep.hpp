#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
namespace star {
// RC0A3: independent, symmetric activity floor. A cell crossing an
// arbitrary activity cutoff must not look like a multi-dex nuclear flash.
inline double burning_log_change(double a,double b,double floor){
    if(!std::isfinite(a)||!std::isfinite(b)||!std::isfinite(floor)||floor<=0.)
        return std::numeric_limits<double>::infinity();
    return std::abs(std::log10(std::max(a,floor)/std::max(b,floor)));
}
//  most restrictive normalized soft limit. Hard gates stay separate.
inline double combined_step_ratio(double structure,double depletion,double physics){
    return std::max({structure,depletion,physics});
}

inline double h211b_limiter(double ratio){
    constexpr double kappa=10.;
    return 1.+kappa*std::atan((ratio-1.)/kappa);
}

struct StepFilter {
    double previous_dt=0, previous_change=0;
    void reset(){previous_dt=previous_change=0;}
    double propose(double dt,double change,double target,double growth,bool restart,double min_factor=.5){
        if(restart)reset();
        const double e=std::max(change,1e-10);
        const bool history=previous_dt>0.&&previous_change>0.;
        const double f=history ? h211b_limiter(std::pow(h211b_limiter(target/e),.25)*
            std::pow(h211b_limiter(target/previous_change),.25)*std::pow(dt/previous_dt,-.25))
            : target/e;
        previous_dt=dt;previous_change=e;
        double next=f;
        if(growth>0.&&next>growth)next=growth;
        if(min_factor>0.&&next<min_factor)next=min_factor;
        return next;
    }
};
}
