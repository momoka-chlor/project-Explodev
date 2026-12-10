#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#include <stdexcept>
#include <type_traits>
namespace star::rc0 {
inline constexpr double hard=1e-7,soft=1e-8;
struct Stats {double all=0,selected=0,energy=0,energy_net_rel=0,adapter_flux=0;long double sum=0,squares=0;unsigned long long total=0;unsigned long long n=0;double mean()const{return n?double(sum/n):0.;}};
template<class Grid> Stats measure(const Grid& f,bool ignore){Stats s;for(const auto& r:f)for(unsigned j=0;j<r.size();++j){double a=std::isfinite(r[j])?std::abs(r[j]):std::numeric_limits<double>::infinity();s.all=std::max(s.all,a);s.squares+=static_cast<long double>(a)*a;++s.total;if(j==1)s.energy=std::max(s.energy,a);if(!(ignore&&j==1)){s.selected=std::max(s.selected,a);s.sum+=a;++s.n;}}return s;}
inline bool accept(Stats s,bool gold,int iter,bool stalled=false){return s.all<=hard&&(!gold||s.selected<=soft||((iter>=12||stalled)&&s.mean()<=soft));}
inline double merit(Stats s,bool gold){return !gold||s.all>hard?s.all:std::max(s.selected,s.all*(soft/hard));}
inline bool improve(Stats b,Stats a,bool gold,double alpha){return std::isfinite(a.all)&&!(b.all<=hard&&a.all>hard)&&(accept(a,gold,0)||merit(a,gold)<merit(b,gold)*(1.-1e-4*alpha));}
// Damped Gauss-Newton direction on the column-scaled normal equations.
// Matrix-free conjugate gradients only produce a trial direction. The caller
// must verify the full nonlinear equations before accepting a model.
template<class SparseGroups,class Grid>
std::vector<double> damped_direction(const SparseGroups& groups,const Grid& f,double damping){
    if(f.empty()||!(damping>0.))return {};
    const size_t width=f.front().size(),size=f.size()*width;
    std::vector<double> scale(size,0.),residual(size,0.),solution(size,0.);
    for(const auto& group:groups)for(const auto& e:group){
        scale[e.col]=std::fma(e.v,e.v,scale[e.col]);
        residual[e.col]=std::fma(-e.v,f[e.row/width][e.row%width],residual[e.col]);
    }
    for(size_t i=0;i<size;++i){
        if(!std::isfinite(residual[i])||!std::isfinite(scale[i]))return {};
        scale[i]=scale[i]>0.?1./std::sqrt(scale[i]):0.;
        residual[i]*=scale[i];
    }
    auto dot=[](const auto& a,const auto& b){
        long double sum=0.;
        for(size_t i=0;i<a.size();++i)sum+=static_cast<long double>(a[i])*b[i];
        return sum;
    };
    std::vector<double> direction=residual,rows(size),image(size),scaled(size);
    const long double initial=dot(residual,residual);
    if(!std::isfinite(initial)||!(initial>0.))return {};
    long double norm=initial;
    for(int step=0;step<48&&norm>1e-4L*initial;++step){
        std::fill(rows.begin(),rows.end(),0.);
        for(size_t i=0;i<size;++i){
            scaled[i]=scale[i]*direction[i];
            image[i]=damping*direction[i];
        }
        for(const auto& group:groups)for(const auto& e:group)
            rows[e.row]=std::fma(e.v,scaled[e.col],rows[e.row]);
        for(const auto& group:groups)for(const auto& e:group)
            image[e.col]=std::fma(e.v*scale[e.col],rows[e.row],image[e.col]);
        const long double curvature=dot(direction,image);
        if(!(curvature>0.)||!std::isfinite(curvature))return {};
        const double alpha=double(norm/curvature);
        for(size_t i=0;i<size;++i){
            solution[i]=std::fma(alpha,direction[i],solution[i]);
            residual[i]=std::fma(-alpha,image[i],residual[i]);
        }
        const long double next=dot(residual,residual);
        if(!std::isfinite(next))return {};
        const double beta=double(next/norm);
        for(size_t i=0;i<size;++i)direction[i]=std::fma(beta,direction[i],residual[i]);
        norm=next;
    }
    if(norm>.25L*initial)return {};
    for(size_t i=0;i<size;++i){
        solution[i]*=scale[i];
        if(!std::isfinite(solution[i]))return {};
    }
    return solution;
}
//  staged mean/max residual limits with original non-energy safety gate.
inline bool staged_accept(const Stats& s,bool gold,bool gold2,bool ignore,int iter){
    if(!std::isfinite(s.all))return false;
    if(!gold&&!gold2)return s.all<=hard;
    const double mean=iter<5?1e-11:iter<10?(gold2?1e-10:1e-8):(gold2?1e-8:1e-6);
    const double max=iter<5?1e-9:iter<10?(gold2?1e-8:1e-6):(gold2?1e-5:1e-4);
    return s.mean()<=mean&&s.selected<=std::min(max,hard)&&(!ignore||s.energy<=hard);
}
// uses selected mean/max; Gold2 uses the newer 5/10 iteration tiers.
inline bool selected_residual_accept(const Stats& stats,bool gold,bool gold2,bool ignore_equL,int iteration){
    if(!std::isfinite(stats.all)||!stats.n)return false;
    const double maximum=ignore_equL?stats.selected:stats.all;
    if(!(gold||gold2))return maximum<=hard;
    const double mean=iteration<5?1e-11:iteration<10?(gold2?1e-10:1e-8):(gold2?1e-8:1e-6);
    const double limit=iteration<5?1e-9:iteration<10?(gold2?1e-8:1e-6):(gold2?1e-5:1e-4);
    return stats.mean()<=mean&&maximum<=limit;
}
enum class TemperatureTier { ordinary, hot, extreme };
inline TemperatureTier newton_temperature_tier(double temperature){
    if(temperature>=2e9)return TemperatureTier::extreme;
    if(temperature>=1e9)return TemperatureTier::hot;
    return TemperatureTier::ordinary;
}
struct CorrectionLimits { double mean, maximum; };
inline CorrectionLimits correction_limits(TemperatureTier tier, int column){
    // Only local ln(T) and ln(rho) receive the high-temperature allowance.
    if(column==2||column==3){
        if(tier==TemperatureTier::extreme)return {3e-4,1e-2};
        if(tier==TemperatureTier::hot)return {1e-4,3e-3};
    }
    return {3e-5,1e-3};
}
enum class Supplement { none, correction_product, hot_correction };

inline Supplement supplementary_candidate(const Stats& s,int iteration,bool fresh,
        TemperatureTier hottest,double correction_mean_ratio,double correction_max_ratio){
    if(iteration<8||!fresh||!s.total||!s.n||!std::isfinite(s.all)||s.all>hard||
       !std::isfinite(s.mean())||s.mean()>2.5*soft||
       !(correction_mean_ratio>=0.&&correction_max_ratio>=0.&&correction_max_ratio<=1.))
        return Supplement::none;
    if(correction_mean_ratio*s.mean()<=soft)return Supplement::correction_product;
    if(hottest!=TemperatureTier::ordinary&&correction_mean_ratio<=1.&&s.mean()<=1.5*soft)
        return Supplement::hot_correction;
    return Supplement::none;
}

// Slope of mean 1/2||F||² along the actual, feasible Newton trial.
template<class Grid> double directional_residual_slope(const Grid& origin,const Grid& trial,double alpha){
    long double product=0.;
    std::size_t count=0;
    for(std::size_t i=0;i<origin.size();++i)for(std::size_t j=0;j<origin[i].size();++j){
        product+=static_cast<long double>(origin[i][j])*(trial[i][j]-origin[i][j]);
        ++count;
    }
    return double(product/(static_cast<long double>(alpha)*count));
}
inline bool supplementary_slope_ok(double slope){
    return std::isfinite(slope)&&slope<=0.&&slope>=-4e-15;
}
// Flash convergence separates the equL residual from the Gold norm,
// while independently limiting both local and global energy defects.
struct FlashAudit {
    double species=0.,energy_local=0.,energy_l1=0.,energy_net=0.;
    double correction_max=std::numeric_limits<double>::infinity();
    double correction_mean=std::numeric_limits<double>::infinity();
};
inline bool flash_staged_accept(const Stats& s,const FlashAudit& a,bool gold,bool gold2,int iter){
    if(!std::isfinite(s.all)||!std::isfinite(a.species)||!std::isfinite(a.energy_local)||
       !std::isfinite(a.energy_l1)||!std::isfinite(a.energy_net)||
       a.species>hard||a.energy_local>1e-5||a.energy_l1>1e-6||a.energy_net>5e-5)return false;
    if(!gold&&!gold2)return s.selected<=hard;
    const double mean=iter<5?1e-11:iter<10?(gold2?1e-10:1e-8):(gold2?1e-8:1e-6);
    const double max=iter<5?1e-9:iter<10?(gold2?1e-8:1e-6):(gold2?1e-5:1e-4);
    return s.mean()<=mean&&s.selected<=max&&
        (s.selected<=hard||(a.correction_max<=1e-3&&a.correction_mean<=3e-5));
}
// Inverse Cox closure for a nonnegative stabilizing composition gradient.
// gradT = gradL + x^2 + 2Ux, gradR = gradT + 9x^3/(8U).
// Algebraic transformation only; the original temperature row is still audited.
template<class T> T inverse_cox_positive(T gradT,T gradL,T U){
    using std::sqrt;
    if(gradT<=gradL)return gradT;
    const T excess=gradT-gradL;
    const T root=excess/(sqrt(U*U+excess)+U);
    return gradT+(9./8.)*root*root*root/U;
}
// Exact inverse of the negative-Ledoux branch in cox_mlt. For B < 0,
// F(x) = x(x+2U) + B/(1+9*x^2/(8*U*(x+2U))) increases monotonically
// from B at x=0. The nonnegative-B branch already has a closed form.
template<class T> T inverse_cox_signed(T target,T ad,double ledoux,T u,double* response=nullptr){
    if(response)*response=1.;
    if(ledoux>=0.)return inverse_cox_positive(target,ad+ledoux,u);
    if(target<=ad+ledoux)return target;
    const T delta=target-ad;
    auto primal=[](const T& x){
        if constexpr(std::is_arithmetic_v<T>)return double(x);
        else return double(x.v);
    };
    const double strength=primal(u), wanted=primal(delta);
    if(!(strength>0.)||!std::isfinite(strength)||!std::isfinite(wanted))
        throw std::domain_error("invalid inverse Cox state");
    const double excess=wanted-ledoux;
    const double coefficient=9./(8.*strength);
    double lo=0.,hi=excess/(std::sqrt(strength*strength+excess)+strength);
    double root=.5*hi;
    for(int it=0;it<48;++it){
        const double a=root+2.*strength;
        const double b=1.+coefficient*root*root/a;
        const double error=root*a+ledoux/b-wanted;
        if(std::abs(error)<=4e-15*std::max({1e-4,std::abs(ledoux),std::abs(wanted)}))break;
        if(error>0.)hi=root;
        else lo=root;
        const double dq=coefficient*(root/a)*(1.+2.*strength/a);
        const double derivative=2.*(root+strength)-ledoux*(dq/b)/b;
        const double next=root-error/derivative;
        root=next>lo&&next<hi?next:.5*(lo+hi);
    }
    // Implicit differentiation at the scalar root avoids differentiating
    // bracket decisions when the caller is constructing a Jacobian.
    const T a=T(root)+2.*u;
    const T c=9./(8.*u);
    const T b=1.+c*root*root/a;
    const T dq=c*(root/a)*(1.+2.*u/a);
    const T derivative=2.*(T(root)+u)-ledoux*(dq/b)/b;
    const T x=T(root)-(root*a+ledoux/b-delta)/derivative;
    if(response)*response=primal(derivative/(2.*(x+u)+3.*c*x*x));
    return ad+ledoux+x*(x+2.*u)+c*x*x*x;
}
template<class T> T signed_log1p(T v){using std::log1p;return v<T(0.)?-log1p(-v):log1p(v);}
inline double flash_merit(const Stats& s){return s.total?std::sqrt(double(s.squares/s.total))+.02*s.all:s.all;}
template<class T> T velocity(T r,double r0,double dt){return (r-T(r0))/dt;}
template<class T> T accel(T r,double r0,double v0,double dt){return (velocity(r,r0,dt)-T(v0))/dt;}
template<class T> T dke(T r,double r0,double v0,double dt){T v=velocity(r,r0,dt);return .5*(v-T(v0))*(v+T(v0));}
// At constant density r^3 is linear in mass. This is the ratio of the
// outer half-cell integral of r^-4 to its midpoint-free inner-face
// approximation. The exact correction tends to one on a fine mesh.
template<class T> T outer_half_cell_gravity_weight(T outer_to_inner_radius){
    using std::pow;
    const T ratio=outer_to_inner_radius;
    const T center=pow(.5*(1.+ratio*ratio*ratio),1./3.);
    return 3./(center*(1.+center+center*center));
}
// Smooth local truncation-error switch: below 1% use point quadrature,
// above 5% use the integrated outer half. Experimental thresholds.
template<class T> T smooth_outer_pressure_weight(T error){
    if(error<=T(.01))return T(0.);
    if(error>=T(.05))return T(1.);
    const T x=(error-.01)/.04;
    return x*x*(3.-2.*x);
}
// Mass-weighted gravity integral over a half-cell for constant specific
// volume. a = volume-centroid radius / face radius; signed_dm is the
// full neighbouring cell mass (negative inward). The factored expression
// cancels the vanishing geometric interval analytically, including a -> 1.
template<class T> T half_cell_gravity_mass(T a,double face_mass,double signed_dm){
    const T d=1.+a+a*a;
    return 3./(a*d)*(face_mass+signed_dm*(a+2.)/(4.*d));
}
template<class T> T integrated_face_gravity_mass(T inner_ratio,T outer_ratio,
        double face_mass,double inner_dm,double outer_dm){
    using std::pow;
    const T a=pow(.5*(1.+inner_ratio*inner_ratio*inner_ratio),1./3.);
    const T b=pow(.5*(1.+outer_ratio*outer_ratio*outer_ratio),1./3.);
    return .5*(inner_dm*half_cell_gravity_mass(a,face_mass,-inner_dm)
              +outer_dm*half_cell_gravity_mass(b,face_mass,outer_dm));
}
// Dual face-mass cells use the same trapezoidal weights as dE/dt.
// Signed RMS preserves kinetic energy (not signed radial momentum).
inline std::vector<double> remap_velocity(const std::vector<double>& old_m,const std::vector<double>& old_v,const std::vector<double>& new_m,double& defect,bool strict){
    struct Edge {double left,right;};
    // Subtract before averaging to retain intervals narrower than one ULP
    // of the enclosed mass, including where long double equals double.
    auto width=[](Edge hi,Edge lo){
        return .5L*(static_cast<long double>(hi.left)-lo.left)+
               .5L*(static_cast<long double>(hi.right)-lo.right);
    };
    auto less=[&](Edge a,Edge b){return width(b,a)>0.;};
    auto dual=[](const std::vector<double>& faces){
        std::vector<Edge> edges;
        edges.reserve(faces.size()+1);
        for(size_t i=0;i<faces.size();++i){
            const double inner=i?faces[i-1]:0.;
            if(!(faces[i]>inner&&std::isfinite(faces[i])))
                throw std::domain_error("invalid velocity remap mesh");
            edges.push_back({inner,faces[i]});
        }
        edges.push_back({faces.back(),faces.back()});
        return edges;
    };
    if(old_m.empty()||new_m.empty()||old_m.size()!=old_v.size()||new_m.back()>old_m.back())
        throw std::domain_error("invalid velocity remap mesh");
    const auto de0=dual(old_m),de1=dual(new_m);
    std::vector<double> vnew(new_m.size());
    long double target=0.,mapped=0.;
    for(size_t j=0;j<old_m.size();++j){
        const long double w=std::max(0.L,width(std::min(de0[j+1],de1.back(),less),de0[j]));
        target+=w*old_v[j]*old_v[j];
    }
    size_t first=0;
    for(size_t i=0;i<new_m.size();++i){
        const Edge lo=de1[i],hi=de1[i+1];
        const long double cell_width=width(hi,lo);
        if(!(cell_width>0.))throw std::domain_error("degenerate velocity remap volume");
        while(first+1<old_m.size()&&!less(lo,de0[first+1]))++first;
        long double vv=0.,sv=0.;
        for(size_t j=first;j<old_m.size()&&less(de0[j],hi);++j){
            const long double w=std::max(0.L,width(std::min(hi,de0[j+1],less),
                                                  std::max(lo,de0[j],less)));
            const long double v=old_v[j];
            vv+=w*v*v;
            sv+=w*v;
        }
        vnew[i]=std::copysign(std::sqrt(double(vv/cell_width)),double(sv));
        mapped+=cell_width*static_cast<long double>(vnew[i])*vnew[i];
    }
    if(target>0&&mapped>0){const double a=std::sqrt(double(target/mapped));for(double& v:vnew)v*=a;}
    else if(target>0&&strict)throw std::domain_error("velocity remap lost kinetic energy");
    long double check=0.;for(size_t i=0;i<new_m.size();++i)check+=width(de1[i+1],de1[i])*static_cast<long double>(vnew[i])*vnew[i];
    defect=double(std::abs(check-target)/std::max(1.L,target));
    if(!std::isfinite(defect)||(strict&&defect>1e-10))throw std::domain_error("velocity remap kinetic energy conservation failure");
    return vnew;
}
// For hydrostatic models, velocity is a diagnostic rather than stored KE.
// Interpolate the diagnostic at fixed enclosed mass; do not rescale it as RMS.
inline std::vector<double> remap_diagnostic_velocity(const std::vector<double>& m,const std::vector<double>& v,const std::vector<double>& new_m){
    if(m.empty()||new_m.empty()||m.size()!=v.size()||new_m.back()>m.back())throw std::domain_error("invalid diagnostic velocity remap mesh");
    std::vector<double> out;out.reserve(new_m.size());
    for(double q:new_m){auto it=std::lower_bound(m.begin(),m.end(),q);size_t j=it-m.begin();
        if(j>=m.size()||q<0.)throw std::domain_error("diagnostic velocity remap outside mass range");
        const double lo=j?m[j-1]:0.,vlo=j?v[j-1]:0.;
        if(!(m[j]>lo))throw std::domain_error("invalid diagnostic velocity mesh");
        out.push_back(q==m[j]?v[j]:vlo+(v[j]-vlo)*(q-lo)/(m[j]-lo));
    }return out;
}
// Explicitly account for kinetic energy entering/leaving the dedt reservoir.
template<class T> T kinetic_change(T r,double r0,double v0,double dt,bool before,bool after){
    if(before&&after)return dke(r,r0,v0,dt);
    if(after){const T v=velocity(r,r0,dt);return .5*v*v;}
    return T(before?-.5*v0*v0:0.);
}
struct HydroMetrics {
    double inertia=0.,mach=0.,heat_ratio=std::numeric_limits<double>::infinity(),kinetic_ratio=0.;
    double pair_inertia=0.,pair_mach=0.; bool valid=true;
    bool activate()const{return pair_inertia>=1e-3||pair_mach>=.01;}
    bool quiet()const{return valid&&inertia<1e-4&&mach<.001&&kinetic_ratio<1e-8&&heat_ratio>=100.;}
};
inline bool hydro_enabled(int mode,bool active,const HydroMetrics& d,int quiet_steps,double quiet_time,double dyn_time){
    if(mode==0)return false;
    if(mode==2)return true;
    if(active)return !(d.quiet()&&quiet_steps>=3&&quiet_time>=3*dyn_time);
    return d.activate();
}
inline double sound_speed(double rho,double p,double t,double pr,double pt,double ad){
    const double den=1.-ad*t*pt/p;
    if(!(rho>0&&p>0&&t>0&&pr>0&&den>0))return 0.;
    const double c2=pr/den;return std::isfinite(c2)?std::sqrt(c2):0.;
}
inline void observe(HydroMetrics& d,double a,double m,double heat,double& last_a,double& last_m,bool eligible){
    if(!eligible){last_a=last_m=0.;return;}
    if(!(std::isfinite(a)&&std::isfinite(m)&&a>=0&&m>=0)){d.valid=false;last_a=last_m=0.;return;}
    d.inertia=std::max(d.inertia,a);d.mach=std::max(d.mach,m);
    d.pair_inertia=std::max(d.pair_inertia,std::min(last_a,a));
    d.pair_mach=std::max(d.pair_mach,std::min(last_m,m));
    d.heat_ratio=std::min(d.heat_ratio,heat);last_a=a;last_m=m;
}
}
