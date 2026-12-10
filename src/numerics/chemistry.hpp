#pragma once
#include <algorithm>
#include <cmath>
#include <numeric>
namespace star::numerics {
// solver_support.f90::check1_chem, merged 112390–112483.
// Raw solver increments remain unchanged; only the physical xa array is edited.
template<class X> bool check1_chem(X& xa,double min_xa,double sum_limit,double clip_limit){
    for(double v:xa)if(!std::isfinite(v)||(min_xa>-1e50&&v<min_xa))return false;
    for(auto& v:xa)v=std::clamp(v,0.,1.);
    const double sum=std::accumulate(xa.begin(),xa.end(),0.);
    if(!std::isfinite(sum)||sum<=0.||std::abs(sum-1.)>sum_limit)return false;
    if(std::abs(sum-1.)>1e-12)for(auto& v:xa)v/=sum;
    if(clip_limit>0.)for(auto& v:xa)if(v<clip_limit)v=0.;
    return true;
}
inline double chemistry_scale(double dt,double xa_start,double xa_scale,double min_scale){
    return std::max(dt*min_scale,std::max(xa_scale,xa_start));
}
}
