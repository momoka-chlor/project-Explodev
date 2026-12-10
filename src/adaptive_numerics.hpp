#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace star::adaptive {

// Preserve a uniform change and avoid spreading a large cell's weight
// across an adjacent fine burning front.
template<class Value>
double spatial_error(const std::vector<double>& dm,size_t i,Value value){
    const size_t n=dm.size();
    if(!n||i>=n)return 0.;
    const size_t reach=(i<2||i+2>=n)?1:2;
    const size_t lo=i>=reach?i-reach:0, hi=std::min(n-1,i+reach);
    double sum=0.,weight_sum=0.;
    for(size_t k=lo;k<=hi;++k){
        const double boundary=((i==0||i+1==n)&&i==k)?2.:1.;
        const double weight=boundary*std::min(dm[k]/dm[i],1.);
        sum+=weight*value(k);
        weight_sum+=weight;
    }
    return sum/weight_sum;
}

// The correction is useful on platforms where long double has double precision.
struct CompensatedSum {
    long double sum=0., error=0.;
    void add(long double x){
        const auto next=sum+x;
        error+=std::abs(sum)>=std::abs(x)?(sum-next)+x:(x-next)+sum;
        sum=next;
    }
    long double value()const{return sum+error;}
};

enum class RemapSource { unchanged, split, merged, revised };
inline RemapSource remap_source(double lo,double hi,double old_lo,double old_hi,double last_hi){
    if(lo==old_lo&&hi==old_hi)return RemapSource::unchanged;
    if(hi<=old_hi)return RemapSource::split;
    if(lo==old_lo&&hi==last_hi)return RemapSource::merged;
    return RemapSource::revised;
}

// Ordinary Newton iterations do not construct per-zone flash luminosity scales.
inline double correction_luminosity_scale(double luminosity,
                                           const std::vector<double>& flash_scale,
                                           size_t zone){
    const double flash=zone<flash_scale.size()?flash_scale[zone]:0.;
    return std::max({1e-6,std::abs(luminosity),flash});
}

struct ResidualHistory {
    double best_mean=std::numeric_limits<double>::infinity(),best_max=std::numeric_limits<double>::infinity();
    double best_correction_mean=std::numeric_limits<double>::infinity(),best_correction_max=std::numeric_limits<double>::infinity();
    double last_merit=std::numeric_limits<double>::infinity();
    int contractions=0, divergent=0;

    void observe(double mean,double maximum,double merit){
        best_mean=std::min(best_mean,mean);
        best_max=std::min(best_max,maximum);
        contractions=merit<.97*last_merit?contractions+1:0;
        divergent=mean>32*best_mean&&maximum>32*best_max?divergent+1:0;
        last_merit=merit;
    }
    void observe_correction(double mean,double maximum){
        best_correction_mean=std::min(best_correction_mean,mean);
        best_correction_max=std::min(best_correction_max,maximum);
    }
};

// Interpolate the squared residual along an undamped Newton direction.
// The estimate is only a trial proposal. The caller still applies its
// original merit, residual and conservation checks.
struct Backtrack {
    double phi0, slope;
    double previous_alpha=0., previous_phi=0.;
    explicit Backtrack(double residual):phi0(residual*residual),slope(-2*phi0){}
    double next(double alpha,double residual){
        const double phi=residual*residual;
        double proposal=.5*alpha;
        if(std::isfinite(phi)&&std::isfinite(phi0)&&phi0>0.){
            const double rhs=(phi-phi0-alpha*slope)/(alpha*alpha);
            if(previous_alpha>alpha){
                const double prev=(previous_phi-phi0-previous_alpha*slope)/(previous_alpha*previous_alpha);
                const double cubic=(rhs-prev)/(alpha-previous_alpha);
                const double quadratic=rhs-cubic*alpha;
                const double discriminant=quadratic*quadratic-3*cubic*slope;
                if(discriminant>=0.&&std::isfinite(discriminant)){
                    const double denominator=quadratic+std::sqrt(discriminant);
                    if(denominator>0.)proposal=-slope/denominator;
                }
            }else if(rhs>0.)proposal=-slope/(2*rhs);
            previous_alpha=alpha;
            previous_phi=phi;
        }
        return std::isfinite(proposal)?std::clamp(proposal,.15*alpha,.65*alpha):.5*alpha;
    }
};

enum class BurningBoundary { inert, hydrogen, helium, heavy };
struct BoundaryScale {double strength,distance;};
// Entries are lower-inside, lower-outside, upper-inside, upper-outside.
inline constexpr BoundaryScale boundary_scales[4][4]={
    {{2.5,.45},{2.8,.50},{2.4,.40},{2.6,.50}},
    {{3.0,.55},{3.4,.65},{2.8,.50},{3.2,.60}},
    {{3.4,.60},{3.8,.65},{3.3,.55},{3.6,.65}},
    {{3.8,.60},{4.2,.70},{3.5,.55},{4.0,.65}}
};

struct RetryHold {
    int remaining=0, clean_steps=0;
    void accepted(int cuts,int iterations,double hard_ratio){
        if(cuts>0){
            remaining=cuts>=3?3:2;
            clean_steps=0;
        }else if(remaining>0){
            ++clean_steps;
            if(iterations<=16&&hard_ratio<.8)--remaining;
            if(clean_steps>=6)remaining=0;
        }
    }
};

}
