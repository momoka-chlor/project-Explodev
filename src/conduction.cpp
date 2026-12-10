#include "conduction.hpp"
#include "interp2d.hpp"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>

namespace star {
namespace {
enum class GridKind { legacy_log_kappa, native_log_chi };
struct Grid {
    GridKind kind = GridKind::legacy_log_kappa;
    std::vector<double> z, r, t, values;
    // Four-value bicubic representation: f, f_xx, f_yy, f_xxyy.
    std::vector<double> fxx, fyy, fxxyy;
};
std::unique_ptr<const Grid> grid;
bool required = false;
constexpr double ln10 = 2.30258509299404568402;
constexpr double sigma_sb = rad*c/4.0;

inline size_t node_index(const Grid& g, size_t iz, size_t ir, size_t it) {
    return (iz*g.r.size()+ir)*g.t.size()+it;
}

double legacy(double rho,double t) {
    return 1e5*std::pow(t/1e7,2)*std::pow(std::max(rho,1e-20)/1e6,-2.3);
}

void validate_axis(const std::vector<double>& a, const char* name, size_t minimum=4) {
    if (a.size()<minimum) throw std::runtime_error(std::string("conduction ")+name+" axis is too short");
    for (size_t i=0;i<a.size();++i) {
        if (!std::isfinite(a[i]) || (i && !(a[i]>a[i-1])))
            throw std::runtime_error(std::string("Invalid conduction ")+name+" axis");
    }
}

void prepare_native_bicubic(Grid& g) {
    const size_t nr=g.r.size(),nt=g.t.size(),count=nr*nt;
    g.fxx.resize(g.values.size());g.fyy.resize(g.values.size());g.fxxyy.resize(g.values.size());
    for(size_t z=0;z<g.z.size();z++){
        auto coeff=interp::bicubic_coefficients(g.r,g.t,[&](size_t i,size_t j){return g.values[node_index(g,z,i,j)];});
        std::copy(coeff.xx.begin(),coeff.xx.end(),g.fxx.begin()+z*count);
        std::copy(coeff.yy.begin(),coeff.yy.end(),g.fyy.begin()+z*count);
        std::copy(coeff.xxyy.begin(),coeff.xxyy.end(),g.fxxyy.begin()+z*count);
    }
}

size_t cell(const std::vector<double>& a, double x) {
    auto it=std::upper_bound(a.begin(),a.end(),x);
    if (it==a.begin()) return 0;
    if (it==a.end()) return a.size()-2;
    return static_cast<size_t>(it-a.begin()-1);
}

interp::BicubicValue eval_native_bicubic(const Grid& g,size_t iz,double x,double y){
    return interp::bicubic_evaluate(g.r,g.t,x,y,[&](size_t i,size_t j,int k){
        const size_t n=node_index(g,iz,i,j);
        return k==0?g.values[n]:k==1?g.fxx[n]:k==2?g.fyy[n]:g.fxxyy[n];
    });
}

double mean_ionic_charge(const Mix& y) {
    double number_sum=0.0, charge_sum=0.0;
    for (int i=0;i<NISO;++i) {
        if (!std::isfinite(y[i])) throw std::domain_error("Nonfinite composition in conductive opacity");
        if (y[i]<=0.0) continue;
        const double number=y[i]; // Mix already stores X_i/A_i
        number_sum+=number;
        charge_sum+=number*static_cast<double>(ZNUC[i]);
    }
    if (!(number_sum>0.0)) throw std::domain_error("No ions in conductive opacity composition");
    return charge_sum/number_sum;
}

ConductiveOpacityResult legacy_result(double rho,double t) {
    return {legacy(rho,t),-2.3,2.0};
}
}

void load_conductive_opacity(const std::string& pack) {
    grid.reset(); required=false;
    if (const char* mode=std::getenv("EXPLODEV_REQUIRE_CONDUCTION")) required=std::string(mode)=="1";
    std::filesystem::path path=std::filesystem::u8path(pack); path.replace_extension(".cond");
    if (const char* p=std::getenv("EXPLODEV_CONDUCTION_TABLE")) if (*p) path=std::filesystem::u8path(p);
    std::ifstream f(path);
    if (!f) {
        if (required || std::getenv("EXPLODEV_CONDUCTION_TABLE"))
            throw std::runtime_error("Conductive opacity table missing: "+path.string());
        return;
    }
    std::string magic; size_t nz,nr,nt;
    if (!(f>>magic>>nz>>nr>>nt) || magic!="S4COND01" || nz<2 || nz>64 || nr<2 || nr>1024 || nt<2 || nt>1024 || nz*nr*nt>8000000)
        throw std::runtime_error("Invalid legacy conductive opacity header");
    auto g=std::make_unique<Grid>();
    auto axis=[&](auto& a,size_t n){a.resize(n);for(size_t i=0;i<n;i++){if(!(f>>a[i])||!std::isfinite(a[i])||(i&&a[i]<=a[i-1]))throw std::runtime_error("Invalid legacy conduction axis");}};
    axis(g->z,nz); axis(g->r,nr); axis(g->t,nt);
    g->values.resize(nz*nr*nt);
    for (auto& v:g->values) if (!(f>>v)||!std::isfinite(v)||std::abs(v)>100) throw std::runtime_error("Invalid legacy conduction opacity node");
    std::string extra; if (f>>extra) throw std::runtime_error("Trailing legacy conduction table data");
    g->kind=GridKind::legacy_log_kappa; grid=std::move(g);
}

void install_conductive_opacity(std::vector<double> z,std::vector<double> r,std::vector<double> t,std::vector<double> log_kappa) {
    auto g=std::make_unique<Grid>();
    g->kind=GridKind::legacy_log_kappa; g->z=std::move(z); g->r=std::move(r); g->t=std::move(t); g->values=std::move(log_kappa);
    if (g->z.size()<2 || g->z.front()<1 || g->z.back()>118 || g->r.size()<2 || g->t.size()<2 ||
        g->values.size()!=g->z.size()*g->r.size()*g->t.size()) throw std::runtime_error("Invalid embedded legacy conduction grid");
    for (const auto* a:{&g->z,&g->r,&g->t}) for(size_t i=0;i<a->size();++i)
        if(!std::isfinite((*a)[i])||(i&&(*a)[i]<=(*a)[i-1])) throw std::runtime_error("Invalid embedded legacy conduction axis");
    for(double v:g->values) if(!std::isfinite(v)||std::abs(v)>100) throw std::runtime_error("Invalid embedded legacy conduction value");
    const char* mode=std::getenv("EXPLODEV_REQUIRE_CONDUCTION"); required=mode&&std::string(mode)=="1";
    grid=std::move(g);
}

void install_native_conduction(std::vector<double> z_log,std::vector<double> r,std::vector<double> t,std::vector<double> log_chi) {
    auto g=std::make_unique<Grid>();
    g->kind=GridKind::native_log_chi; g->z=std::move(z_log); g->r=std::move(r); g->t=std::move(t); g->values=std::move(log_chi);
    validate_axis(g->z,"logZbar"); validate_axis(g->r,"logRho"); validate_axis(g->t,"logT");
    const size_t n=g->z.size()*g->r.size()*g->t.size();
    if(g->values.size()!=n || n>8000000) throw std::runtime_error("Invalid conduction data size");
    if(g->z.front()>0.0 || g->z.back()<std::log10(26.0)-1e-10) throw std::runtime_error("conduction Zbar axis does not cover 1..26");
    for(double v:g->values) if(!std::isfinite(v)||std::abs(v)>100) throw std::runtime_error("Invalid log thermal conductivity node");
    prepare_native_bicubic(*g);
    const char* mode=std::getenv("EXPLODEV_REQUIRE_CONDUCTION"); required=mode&&std::string(mode)=="1";
    grid=std::move(g);
}

void unload_conductive_opacity(){grid.reset();required=false;}
bool has_conductive_opacity(){return bool(grid);}

ConductiveOpacityResult conductive_opacity_with_derivatives(double rho,double t,const Mix& y,bool composition_derivative) {
    if (!(rho>0.0) || !(t>0.0) || !std::isfinite(rho) || !std::isfinite(t))
        throw std::domain_error("Invalid rho/T in conductive opacity");
    if (!grid) return legacy_result(rho,t);
    const auto& g=*grid;
    const double zbar=mean_ionic_charge(y);
    const double lrho_in=std::log10(rho), lt_in=std::log10(t);
    if (g.kind==GridKind::native_log_chi) {
        const double lrho=std::clamp(lrho_in,g.r.front(),g.r.back());
        const double lt=std::clamp(lt_in,g.t.front(),g.t.back());
        const double zlog=std::clamp(std::log10(std::max(1e-30,zbar)),g.z.front(),g.z.back());
        const bool clipped_rho=lrho!=lrho_in, clipped_t=lt!=lt_in;
        size_t iz1=0,iz2=0; double alpha=0.0;
        if(zlog<=g.z.front()) iz1=iz2=0;
        else if(zlog>=g.z.back()) iz1=iz2=g.z.size()-1;
        else { iz2=cell(g.z,zlog)+1; iz1=iz2-1; alpha=(zlog-g.z[iz1])/(g.z[iz2]-g.z[iz1]); }
        const auto a=eval_native_bicubic(g,iz1,lrho,lt);
        double log_chi=a.f, dlogchi_drho=a.dx, dlogchi_dT=a.dy,dlnkap_dzbar=0.;
        if(iz2!=iz1) {
            const auto b=eval_native_bicubic(g,iz2,lrho,lt);
            log_chi=(1.0-alpha)*a.f+alpha*b.f;
            if(composition_derivative)dlnkap_dzbar=-(b.f-a.f)/((g.z[iz2]-g.z[iz1])*zbar);
            dlogchi_drho=(1.0-alpha)*a.dx+alpha*b.dx;
            dlogchi_dT=(1.0-alpha)*a.dy+alpha*b.dy;
        }
        // condint.f90 explicitly zeros the clipped derivative in the Z-interpolated
        // branch. At the first/last Z slices the zero-slope spline BC already gives 0.
        if(clipped_rho) dlogchi_drho=0.0;
        if(clipped_t) dlogchi_dT=0.0;
        const double log_kappa=3.0*lt_in-lrho_in-log_chi+std::log10(16.0*sigma_sb/3.0);
        return {std::pow(10.0,log_kappa),-1.0-dlogchi_drho,3.0-dlogchi_dT,dlnkap_dzbar};
    }
    // Compatibility path for old S4COND01/S4COND02 log-opacity tables.
    const double lr=lrho_in, lt=lt_in;
    if(!(zbar>=g.z.front()&&zbar<=g.z.back()&&lr>=g.r.front()&&lr<=g.r.back()&&lt>=g.t.front()&&lt<=g.t.back())) {
        if(required) throw std::domain_error("Outside legacy conductive opacity domain");
        return legacy_result(rho,t);
    }
    const interp::Jet rj(lr,1.0,0.0), tj(lt,0.0,1.0);
    const auto log_table=interp::pchip(g.z,interp::Jet(zbar),[&](size_t k){
        return interp::monotone_surface(g.r,g.t,rj,tj,[&](size_t i,size_t j){return g.values[(k*g.r.size()+i)*g.t.size()+j];});
    });
    auto edge=[](interp::Jet x,const std::vector<double>& a){
        return interp::smooth5((x-a.front())/(a[1]-a[0]))*
               interp::smooth5((a.back()-x)/(a.back()-a[a.size()-2]));
    };
    const auto w=required?interp::Jet(1.0):edge(rj,g.r)*edge(tj,g.t);
    const auto log_legacy=interp::Jet(std::log10(legacy(rho,t)),-2.3,2.0);
    const auto log_mix=(interp::Jet(1.0)-w)*log_legacy+w*log_table;
    double dz=0.;
    if(composition_derivative){
        const auto zjet=interp::pchip(g.z,interp::Jet(zbar,1.,0.),[&](size_t k){
            return interp::Jet(interp::monotone_surface(g.r,g.t,interp::Jet(lr),interp::Jet(lt),[&](size_t i,size_t j){return g.values[(k*g.r.size()+i)*g.t.size()+j];}).v);
        });
        dz=ln10*w.v*zjet.q;
    }
    return {std::pow(10.0,log_mix.v),log_mix.q,log_mix.t,dz};
}

double conductive_opacity(double rho,double t,const Mix& y) {
    return conductive_opacity_with_derivatives(rho,t,y).kappa;
}
}
