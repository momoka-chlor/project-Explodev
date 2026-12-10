#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
namespace star::numerics {
// Reconstructed from solver_support/adjust_correction, merged 119437--119651.
struct Trial {bool valid=false;double objective=std::numeric_limits<double>::infinity();std::string error;};
struct LineResult {bool success=false;double coefficient=0.,objective=0.;std::string error;};
template<class Eval> LineResult adjust_correction(double min_coeff,double max_coeff,double fold,double slope,bool first_model,Eval evaluate){
    if(!std::isfinite(fold)||!std::isfinite(slope)||!(max_coeff>0.))return {false,0.,fold,"invalid line search input"};
    const bool skip=min_coeff==1.;
    const double minimum=std::min(min_coeff,max_coeff);
    double alam=max_coeff,alam2=0.,f2=0.;bool first=true;
    for(int iter=0;iter<1000;++iter){
        const double coeff=std::max(minimum,alam);const Trial t=evaluate(coeff);
        if(!t.valid){if(alam>minimum){alam=std::max(alam/10.,minimum);continue;}return {false,coeff,t.objective,t.error};}
        if(skip)return {true,coeff,t.objective,{}};
        const double f=t.objective;
        if(!std::isfinite(f)){if(alam>minimum){alam=std::max(alam/10.,minimum);continue;}return {false,coeff,f,"nonfinite objective"};}
        if(f<=std::max(fold/2.,fold+.01*coeff*slope)||alam<=minimum)return {true,coeff,f,{}};
        double tmp;
        if(first){tmp=-slope/(2.*(f-fold-slope));first=false;}
        else{const double rhs1=f-fold-alam*slope,rhs2=f2-fold-alam2*slope;
          const double a1=(rhs1/(alam*alam)-rhs2/(alam2*alam2))/(alam-alam2),a2=(-alam2*rhs1/(alam*alam)+alam*rhs2/(alam2*alam2))/(alam-alam2);
          if(a1==0.)tmp=-slope/(2.*a2);else{const double disc=a2*a2-3.*a1*slope;tmp=disc<0.?alam*.2:a2<=0.?(-a2+std::sqrt(disc))/(3.*a1):-slope/(a2+std::sqrt(disc));}
          tmp=std::min(tmp,.2*alam);
        }
        alam2=alam;f2=f;double next=std::max({std::isfinite(tmp)?tmp:.2*alam,.2*alam,minimum});
        // C++ guard against a repeated nonprogressing candidate.
        if(!(next<alam))next=std::max(minimum,.2*alam);
        if(!(next<alam))return {false,coeff,f,"line search no progress"};
        alam=next;
    }
    return {false,0.,fold,"line search iteration limit"};
}
}
