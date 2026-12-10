#pragma once
#include "solver_controls.hpp"
#include <cmath>
#include <algorithm>
#include <stdexcept>
namespace star::numerics {
// solver_support.f90: set_xscale_info, sizequ, sizeB.
// Adaptation: separate Explodev flux unknowns from native structure and chemistry.
struct CorrectionMetrics {double mean=0.,maximum=0.,flux_max=0.; int count=0;};
template<class Grid,class MixGrid,class Cells,class MassArray,class Vec>
CorrectionMetrics sizeB(const Controls& ctl,const Grid& start,const Grid& current,
    const MixGrid& xa,const Cells& old,const Vec& velocity,const Vec& velocity_start,const MassArray& A,
    const Vec& B,int ns,int width,bool hydro,bool u_mode,double luminosity_unit,double radius_unit=1.){
    CorrectionMetrics result; double sum=0.,sum_xa=0.;int nx=0;
    const int nz=int(start.size()),vi=width-1;
    for(int i=nz-1;i>=0;--i){
        auto term=[&](double x,bool max=true){
            if(!std::isfinite(x))throw std::domain_error("sizeB: nonfinite correction");
            x=std::abs(x);sum+=x;++result.count;
            if(max)result.maximum=std::max(result.maximum,x);
        };
        for(int j=0;j<4;++j){
            if(j==1&&!ctl.include_L_in_correction_limits)continue;
            double scale=std::max(1.,std::abs(start[i][j]+(j==0?std::log(radius_unit):0.)));
            if(j==1){
                scale=std::max(1.,std::abs(start[i][j]*luminosity_unit));
                term(B[i*width+j]*luminosity_unit/scale/
                    (.1*old.back().l+std::abs(current[i][j]*luminosity_unit)));
            }else term(B[i*width+j]/scale);
        }
        if(hydro&&(u_mode?ctl.include_u_in_correction_limits:ctl.include_v_in_correction_limits)){
            const auto& z=old[i];
            const double cs=std::sqrt(std::max(1.,z.dPdrho+z.ad*z.t*z.dPdT/z.rho));
            term(B[i*width+vi]/std::max(1.,std::abs(velocity_start[i]))/(.1*cs+std::abs(velocity[i])));
        }
        for(int k=0;k<ns;++k){
            const double x=A[k]*xa[i][k];
            const double b=B[i*width+4+k]/std::max(ctl.xa_scale,x);
            if(!std::isfinite(b))throw std::domain_error("sizeB: nonfinite abundance correction");
            if(x>=ctl.correction_xa_limit){++nx;sum_xa+=std::abs(b);
                if(!ctl.ignore_species_in_max_correction)result.maximum=std::max(result.maximum,std::abs(b));}
            result.flux_max=std::max(result.flux_max,std::abs(B[i*width+4+ns+k]));
        }
        // Preserve upstream cumulative species mean, then repeated species loop.
        if(nx){++result.count;sum+=sum_xa/nx;}
        for(int k=0;k<ns;++k){const double x=A[k]*xa[i][k];if(x>=ctl.correction_xa_limit)
            term(B[i*width+4+k]/std::max(ctl.xa_scale,x),!ctl.ignore_species_in_max_correction);}
    }
    result.mean=result.count?sum/result.count:0.;
    return result;
}
template<class Grid,class Stats>
Stats sizequ(const Grid& f,int ns,bool hydro,bool ignoreL){
    Stats s;const int vi=4+2*ns;
    for(auto it=f.rbegin();it!=f.rend();++it){
        for(int j=0;j<=vi;++j){
            if(j==vi&&!hydro)continue;
            const double a=std::abs((*it)[j]);
            if(!std::isfinite(a)){s.all=s.selected=INFINITY;s.sum=INFINITY;s.n=1;return s;}
            s.all=std::max(s.all,a);s.squares+=(long double)a*a;++s.total;
            if(j==1)s.energy=std::max(s.energy,a);
            if(j>=4+ns&&j<vi){s.adapter_flux=std::max(s.adapter_flux,a);continue;}
            // Explodev equation(): row 1 is equL, row 3 is the thermal gradient.
            if(ignoreL&&j==1)continue;
            s.selected=std::max(s.selected,a);s.sum+=a;++s.n;
        }
    }
    // The upstream second chemistry pass occurs after ALL cells in the first
    // pass, not interleaved per cell. Keep its summation order.
    for(auto it=f.rbegin();it!=f.rend();++it)
        for(int k=0;k<ns;++k){s.sum+=std::abs((*it)[4+k]);++s.n;}
    return s;
}
}
