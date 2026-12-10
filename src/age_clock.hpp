#pragma once
#include <cmath>
#include <algorithm>
#include <limits>
namespace star {
// Two binary64 words. Error-free TwoSum (no long-double ABI assumptions).
// The high word is the legacy rounded absolute age; low retains sub-ULP time.
inline void advance_age(double& high,double& low,double dt) {
    const double s=high+dt;
    const double b=s-high;
    const double err=(high-(s-b))+(dt-b);
    const double t=low+err;
    const double h=s+t;
    const double q=h-s;
    low=(s-(h-q))+(t-q);
    high=h;
}
inline double remaining_age(double target,double high,double low) {
    return (target-high)-low;
}
// The rounded remaining distance may leave a sub-roundoff residual after
// TwoSum. If that entire interval was accepted, close at the target exactly.
inline void advance_toward_age(double& high,double& low,double dt,double target) {
    if(dt==remaining_age(target,high,low)){
        high=target;
        low=0.;
    }else{
        advance_age(high,low,dt);
    }
}
inline bool valid_age_offset(double high,double low) {
    return std::isfinite(low)&&std::abs(low)<=std::max(std::nextafter(high,std::numeric_limits<double>::infinity())-high,high-std::nextafter(high,-std::numeric_limits<double>::infinity()));
}
}
