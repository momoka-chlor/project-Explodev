#include "thermo_exact_cache.hpp"
#include "tables.hpp"
#include "thermo_results.hpp"
#include "x_dual.hpp"
#include <thread>
#include <type_traits>
#include <mutex>
#include <sstream>
#include "physics.hpp"
#include "interp2d.hpp"
#include "conduction.hpp"
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <fstream>
#include <filesystem>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <vector>
#include <utility>
namespace star {
namespace {
using Axis=std::vector<double>;
using interp::Jet;

// A monotone lookup hint for irregular axes. Upper-bound semantics at exact
// knots and boundary clamping are identical to the direct binary search.
struct AxisSearch {
    double scale=0;
    std::vector<std::uint16_t> hints;
    void prepare(const Axis& a){
        scale=double(a.size()-1)/(a.back()-a.front());
        if(!std::isfinite(scale)||scale<=0)return;
        hints.resize(a.size());
        size_t i=0;
        for(size_t j=0;j<a.size();++j){
            const double v=a.front()+double(j)/scale;
            while(i+2<a.size()&&a[i+1]<=v)++i;
            hints[j]=static_cast<std::uint16_t>(i);
        }
    }
    size_t cell(const Axis& a,double x) const;
};

struct SlopeBand {
    size_t first=0,count=0;
    Axis data;
    bool covers(size_t cell) const {return count>1&&cell>=first&&cell-first<count-1;}
    double at(size_t row,size_t node) const {return data[row*count+node-first];}
};
struct RowSlopes {
    std::array<SlopeBand,3> bands;
    const SlopeBand* covering(size_t cell) const {
        for(const auto& band:bands)if(band.covers(cell))return &band;
        return nullptr;
    }
    bool covers(size_t cell) const {return covering(cell)!=nullptr;}
};
struct Kap {Axis r,t,value; AxisSearch r_search,t_search; RowSlopes slopes;};
using ByX=std::map<double,Kap>;
using Family=std::map<double,ByX>;
// Nodal first/second derivative weights of the local degree <=4
// Lagrange polynomial. Truncated source domains must not influence distant
// physical cells, as can happen with a globally fitted spline.
struct Stencil {size_t first=0,count=0;std::array<double,5> d1{},d2{};};
std::vector<Stencil> stencils(const Axis& a){
    std::vector<Stencil> out(a.size());
    for(size_t i=0;i<a.size();i++){
        auto& s=out[i];s.count=std::min<size_t>(5,a.size());
        s.first=std::min(i>2?i-2:0,a.size()-s.count);
        for(size_t k=0;k<s.count;k++){
            double v=1.,dv=0.,ddv=0.;
            for(size_t l=0;l<s.count;l++)if(l!=k){
                const double den=a[s.first+k]-a[s.first+l],num=a[i]-a[s.first+l];
                ddv=(ddv*num+2*dv)/den;dv=(dv*num+v)/den;v*=num/den;
            }
            s.d1[k]=dv;s.d2[k]=ddv;
        }
    }
    return out;
}
constexpr std::array<double Gas::*,15> gas_fields={
    &Gas::p,&Gas::u,&Gas::ne,&Gas::ad,&Gas::cv,&Gas::cp,&Gas::dPdrho,&Gas::dPdT,
    &Gas::maxwell_defect,&Gas::gamma1,&Gas::gamma3_minus_one,&Gas::chi_t,&Gas::chi_rho,
    &Gas::delta,&Gas::dUdrho
};
using EntropyFields=std::array<double,3>;
template<class Function>
void for_each_field(Gas& out,Function&& apply){
    for(auto field:gas_fields)
        out.*field=apply([field](const Gas& gas){return gas.*field;});
}
template<class Function>
void for_each_field(EntropyFields& out,Function&& apply){
    for(size_t i=0;i<out.size();++i)
        out[i]=apply([i](const EntropyFields& entropy){return entropy[i];});
}

struct ResponseGrid {
    size_t first=0,count=0;
    std::vector<Gas> nodes,slopes;
    std::vector<EntropyFields> entropy_results,entropy_slopes;
    size_t index(size_t i,size_t j) const {return i*count+j-first;}
    std::uint64_t bytes() const {
        return (nodes.capacity()+slopes.capacity())*sizeof(Gas)+
            (entropy_results.capacity()+entropy_slopes.capacity())*sizeof(EntropyFields);
    }
};
struct DTGrid {
    Axis q,t;
    std::vector<Stencil> qs,ts;
    std::vector<std::array<float,3>> legacy_nodes;
    std::array<Axis,4> potential;
    std::vector<float> log_ne;
    std::array<Axis,2> independent_log;
    Axis log_entropy,raw_log_ne;
    AxisSearch q_search,t_search;
    std::array<RowSlopes,4> slopes;
    ResponseGrid response;
};
bool potential_requested(){
    static const bool selected=[](){
        const char* value=std::getenv("EXPLODEV_EOS_MODE");
        return value && std::strcmp(value,"consistent")==0;
    }();
    return selected;
}

// OPAL logS is rounded in the source tables. Average neighboring F/T
// after transporting them to the central node with the measured P and E.
// Each symmetric pass reproduces a constant or locally quadratic potential.
// Binomial weights damp quantization noise before taking second derivatives.
void smooth_axis(Axis& h,const Axis& deriv,const Axis& coord,size_t stride){
    Axis source=h;
    for(size_t k=0;k<h.size();k++){
        const size_t j=(k/stride)%coord.size();
        if(j==0||j+1==coord.size())continue;
        const double dl=coord[j]-coord[j-1],dr=coord[j+1]-coord[j];
        const double l=source[k-stride]+.5*dl*(deriv[k-stride]+deriv[k]);
        const double r=source[k+stride]-.5*dr*(deriv[k+stride]+deriv[k]);
        h[k]=.5*(source[k]+(dr*l+dl*r)/(dl+dr));
    }
}
void prepare_potential(DTGrid& g,bool opal){
    constexpr double ln10=2.30258509299404568402;
    Axis hq,ht;
    if(opal){hq.resize(g.potential[0].size());ht.resize(hq.size());}
    g.qs=stencils(g.q);g.ts=stencils(g.t);
    for(size_t i=0;i<g.q.size();i++)for(size_t j=0;j<g.t.size();j++){
        const double t=std::pow(10.,g.t[j]),rho=std::pow(10.,g.q[i]+2*g.t[j]-12.);
        auto& h=g.potential[0][i*g.t.size()+j];
        const size_t k=i*g.t.size()+j;
        if(opal){
            const bool raw=!g.raw_log_ne.empty();
            const double p_over_rho=raw?std::pow(10.,g.independent_log[0][k])/rho:g.potential[1][k]/ln10;
            const double e=raw?std::pow(10.,g.independent_log[1][k]):h-(g.potential[2][k]-2*g.potential[1][k])/ln10;
            hq[k]=ln10*p_over_rho/t;
            ht[k]=2*hq[k]-ln10*(e-rad*std::pow(t,4)/rho)/t;
        }
        h=h/t+rad*t*t*t/(3*rho);
    }
    if(opal){
        for(int pass=0;pass<3;pass++){
            smooth_axis(g.potential[0],hq,g.q,g.t.size());
            smooth_axis(g.potential[0],ht,g.t,1);
        }
    }
}
struct FreeGrid { DTGrid coarse,fine; };
}
struct Tables {
    std::map<double,std::map<double,DTGrid>> dt;
    std::map<double,std::map<double,FreeGrid>> free_eos;
    Axis d,t,free;
    AxisSearch d_search,t_search;
    unsigned long long id=0;
    bool extended_free=false;
    mutable table_detail::ExactThermoCache exact_thermo;
    std::vector<std::vector<std::array<double,7>>> rates;
    std::array<Family,2> hot,cool;
    bool thermodynamically_consistent=false;
    struct Memory {
        std::uint64_t eos_raw=0,eos_interp=0,kap_raw=0,kap_interp=0,
                      response=0,response_interp=0,exact_thermo=0,total=0,valid=0,entropy_valid=0,
                      eos_eligible=0,eos_covered=0;
        double seconds=0.,precompute_seconds=0.;
    } memory;
};
namespace {
std::shared_ptr<const Tables> data;
thread_local TableHandle attached_data;
thread_local const Tables* initialization_tables=nullptr;
struct InitializeOnThread {
    const Tables* previous=initialization_tables;
    explicit InitializeOnThread(const Tables& tables){initialization_tables=&tables;}
    ~InitializeOnThread(){initialization_tables=previous;}
};
std::atomic<unsigned long long> generation{0};
std::atomic<int> selected_opacity_family{0};
std::atomic<unsigned long long> opacity_revision{0};
const Tables* active_data(){
    if(initialization_tables)return initialization_tables;
    return attached_data?attached_data.get():data.get();
}
bool prepared_free(const Tables& tables,double log_temperature,double z){
    return tables.extended_free||(z>=0.&&z<.08&&log_temperature>=3.&&log_temperature<=9.);
}
struct Reader {
    std::ifstream file;
    TableMemoryCheck memory_check;
    table_detail::Budget& budget;
    std::streamoff file_size=0;
    std::uint64_t eos_stencils_bytes=0;
    explicit Reader(const std::string& path,TableMemoryCheck check,table_detail::Budget& limit)
        :file(std::filesystem::u8path(path),std::ios::binary),memory_check(std::move(check)),budget(limit){
        if(!file)throw std::runtime_error("Cannot open pack");
        file.exceptions(std::ios::badbit|std::ios::failbit);
        file.seekg(0,std::ios::end);
        file_size=file.tellg();
        file.seekg(0);
    }
    void before_allocate(std::size_t bytes){
        if(memory_check)memory_check(bytes);
        budget.base_allocate(bytes);
        budget.report(TablePhase::loading,static_cast<unsigned>(100*std::streamoff(file.tellg())/file_size));
    }
    template<class T>T scalar(){T v;file.read(reinterpret_cast<char*>(&v),sizeof(v));return v;}
    unsigned count(unsigned max,unsigned min=1){
        auto n=scalar<uint32_t>();if(n<min||n>max)throw std::runtime_error("Invalid pack count");return n;
    }
    Axis values(size_t n){
        before_allocate(n*sizeof(double));
        Axis a(n);file.read(reinterpret_cast<char*>(a.data()),n*sizeof(double));
        for(auto v:a)if(!std::isfinite(v))throw std::runtime_error("Nonfinite table data");
        return a;
    }
    Axis axis(unsigned n){
        auto a=values(n);for(unsigned i=1;i<n;i++)if(a[i]<=a[i-1])throw std::runtime_error("Unsorted axis");
        return a;
    }
    std::vector<float> float_values(size_t n){
        before_allocate(n*sizeof(float));
        std::vector<float> a(n);
        file.read(reinterpret_cast<char*>(a.data()),n*sizeof(float));
        for(float v:a)if(!std::isfinite(v))throw std::runtime_error("Nonfinite Float32 table data");
        return a;
    }
    DTGrid dtgrid(bool potential_format,bool raw_format,bool opal=false){
        auto nq=count(2048,2),nt=count(2048,2);
        DTGrid g;g.q=axis(nq);g.t=axis(nt);
        const size_t n=size_t(nq)*nt;
        if(raw_format){
            for(auto& field:g.independent_log)field=values(n);
            g.log_entropy=values(n);g.raw_log_ne=values(n);
            // Only account for materialized fields.
            const char* eager=std::getenv("EXPLODEV_E_EAGER_POTENTIAL");
            const bool defer=!potential_requested()&&!(eager&&std::strcmp(eager,"1")==0);
            if(!defer){
            before_allocate(n*sizeof(double));
            g.potential[0].resize(n);
            for(size_t i=0;i<nq;++i){
                budget.check_cancelled();
                for(size_t j=0;j<nt;++j){
                    const size_t k=i*nt+j;
                    g.potential[0][k]=std::pow(10.,g.independent_log[1][k])-std::pow(10.,g.t[j]+g.log_entropy[k]);
                }
            }
            }
            const auto stencil_bytes=(nq+nt)*sizeof(Stencil);
            before_allocate(stencil_bytes);
            eos_stencils_bytes+=stencil_bytes;
            if(defer){g.qs=stencils(g.q);g.ts=stencils(g.t);}
            else {
                const auto temporary=opal&&potential_requested()?2*n*sizeof(double):0;
                budget.allocate_temporary(temporary);
                prepare_potential(g,opal && potential_requested());
                budget.release_temporary(temporary);
            }
        }else if(potential_format){
            for(auto& field:g.potential)field=values(n);
            g.log_ne=float_values(n);
            // Decode the historical Pgas, total e and total s before
            // converting the scalar free-energy field into material F/T.
            if(!potential_requested()){
                for(auto& field:g.independent_log){before_allocate(n*sizeof(double));field.resize(n);}
                before_allocate(n*sizeof(double));g.log_entropy.resize(n);
                constexpr double ln10=2.30258509299404568402;
                for(size_t i=0;i<nq;i++)for(size_t j=0;j<nt;j++){
                    const size_t k=i*nt+j;
                    const double fq=g.potential[1][k],ft=g.potential[2][k];
                    const double rho=std::pow(10.,g.q[i]+2*g.t[j]-12.);
                    g.independent_log[0][k]=std::log10(rho*fq/ln10);
                    g.independent_log[1][k]=std::log10(g.potential[0][k]-(ft-2*fq)/ln10);
                    g.log_entropy[k]=std::log10((2*fq-ft)/(ln10*std::pow(10.,g.t[j])));
                }
            }
            const auto stencil_bytes=(nq+nt)*sizeof(Stencil);
            before_allocate(stencil_bytes);
            eos_stencils_bytes+=stencil_bytes;
            const auto temporary=opal&&potential_requested()?2*n*sizeof(double):0;
            budget.allocate_temporary(temporary);
            prepare_potential(g,opal && potential_requested());
            budget.release_temporary(temporary);
            for(int c=1;c<4;c++){budget.release(g.potential[c].size()*sizeof(double));Axis().swap(g.potential[c]);}
        }else{
            before_allocate(n*sizeof(g.legacy_nodes[0]));
            g.legacy_nodes.resize(n);
            file.read(reinterpret_cast<char*>(g.legacy_nodes.data()),g.legacy_nodes.size()*sizeof(g.legacy_nodes[0]));
            for(const auto& node:g.legacy_nodes)for(float v:node)if(!std::isfinite(v))
                throw std::runtime_error("Nonfinite legacy EOS node");
        }
        return g;
    }
    Family family(unsigned min){
        Family result;auto n=count(5000,min);
        for(unsigned i=0;i<n;i++){
            double x=scalar<double>(),z=scalar<double>();
            if(!(x>=0&&x<=1&&z>=0&&z<=1))throw std::runtime_error("Invalid X/Z");
            auto nr=count(256,2),nt=count(1000,2);
            Kap k{axis(nr),axis(nt),values(nr*nt),{},{},{}};
            // Transpose once so the inner temperature interpolation touches
            // neighboring nodes on the same cache line.
            Axis raw=std::move(k.value);
            const auto temporary=raw.size()*sizeof(double);
            budget.allocate_temporary(temporary);
            k.value.resize(raw.size());
            for(size_t j=0;j<nt;++j)for(size_t r=0;r<nr;++r)
                k.value[r*nt+j]=raw[j*nr+r];
            Axis().swap(raw);
            budget.release_temporary(temporary);
            if(!result[z].emplace(x,std::move(k)).second)throw std::runtime_error("Duplicate X/Z opacity grid");
        }
        return result;
    }
};
size_t bin(const Axis& a,double v){
    auto pos=std::upper_bound(a.begin(),a.end(),v)-a.begin();
    return static_cast<size_t>(std::clamp<std::ptrdiff_t>(pos-1,0,a.size()-2));
}
size_t AxisSearch::cell(const Axis& a,double x) const{
    if(hints.empty()||!std::isfinite(x)||x<=a.front()||x>=a.back())return bin(a,x);
    const auto position=static_cast<size_t>(std::clamp((x-a.front())*scale,0.,double(hints.size()-1)));
    size_t i=hints[position];
    for(int corrections=0;corrections<3;++corrections){
        if(x<a[i])--i;
        else if(x>=a[i+1]&&i+2<a.size())++i;
        else return i;
    }
    return bin(a,x);
}
double frac(double x,double a,double b){return std::clamp((x-a)/(b-a),0.,1.);}
double lerp(double a,double b,double w){return a+(b-a)*w;}
double smooth(double w){w=std::clamp(w,0.,1.);return w*w*(3-2*w);}
struct Basis {
    double v[2],d[2],dv[2],dd[2],d2v[2],d2d[2];
};
Basis hermite(double x,double h){
    double x2=x*x,h2=h*h;
    return {{(1+2*x)*(1-x)*(1-x),x2*(3-2*x)},
            {h*x*(1-x)*(1-x),h*x2*(x-1)},
            {6*x*(x-1)/h,6*x*(1-x)/h},
            {1-4*x+3*x2,3*x2-2*x},
            {(12*x-6)/h2,(6-12*x)/h2},
            {(6*x-4)/h,(6*x-2)/h}};
}
// Shape-preserving cubic Hermite interpolation. Adjacent cells share node
// slopes, so the interpolant is C1 without introducing spline overshoot.
template<class F>double pchip_at(const Axis& a,double x,size_t i,F f){
    const size_t n=a.size();
    double values[4]{};bool ready[4]{};
    auto value=[&](size_t k){
        const size_t slot=k+1-i;
        if(!ready[slot]){values[slot]=f(k);ready[slot]=true;}
        return values[slot];
    };
    auto sec=[&](size_t k){return (value(k+1)-value(k))/(a[k+1]-a[k]);};
    auto slope=[&](size_t k){
        if(k==0)return sec(0);
        if(k+1==n)return sec(n-2);
        double l=sec(k-1),r=sec(k);
        if(l==0.||r==0.||std::signbit(l)!=std::signbit(r))return 0.;
        double hl=a[k]-a[k-1],hr=a[k+1]-a[k];
        double w1=2*hr+hl,w2=hr+2*hl;
        return (w1+w2)/(w1/l+w2/r);
    };
    auto h=hermite(frac(x,a[i],a[i+1]),a[i+1]-a[i]);
    return h.v[0]*value(i)+h.v[1]*value(i+1)+h.d[0]*slope(i)+h.d[1]*slope(i+1);
}
template<class F>double pchip(const Axis& a,double x,F f){
    return pchip_at(a,x,bin(a,x),f);
}

double limited_row_slope(const Axis& axis,size_t j,double left,double right){
    if(j==0)return right;
    if(j+1==axis.size())return left;
    if(left!=0.&&right!=0.&&std::signbit(left)==std::signbit(right)){
        const double hl=axis[j]-axis[j-1],hr=axis[j+1]-axis[j];
        const double w1=2*hr+hl,w2=hr+2*hl;
        return (w1+w2)/(w1/left+w2/right);
    }
    return 0.;
}
template<class F>
void prepare_slopes(SlopeBand& out,const Axis& axis,size_t rows,size_t first,size_t last,
                    bool prefer_hot,table_detail::Budget& budget,F node){
    if(last<=first||out.count)return;
    size_t count=last-first+1;
    Axis prepared;
    for(;count>=2;count/=2){
        if(budget.extra_fits(rows*count*sizeof(double))){
            try{prepared.resize(rows*count);break;}
            catch(const std::bad_alloc&){budget.note_allocation_failure();}
        }else budget.note_skip();
    }
    if(prepared.empty())return;
    if(prefer_hot)first=last+1-count;
    if(prepared.capacity()>rows*count&&!budget.extra_fits(prepared.capacity()*sizeof(double))){
        budget.note_skip();return;
    }
    for(size_t i=0;i<rows;++i){
        budget.check_cancelled();
        const auto secant=[&](size_t j){
            return (node(i,j+1)-node(i,j))/(axis[j+1]-axis[j]);
        };
        double left=first?secant(first-1):0.;
        for(size_t j=first;j<first+count;++j){
            const double right=j+1<axis.size()?secant(j):0.;
            prepared[i*count+j-first]=limited_row_slope(axis,j,left,right);
            left=right;
        }
    }
    out={first,count,std::move(prepared)};
    budget.extra_allocated(out.data.capacity()*sizeof(double));
}
template<class F>
double scalar_row(const Axis& t,double v,size_t cell,const Basis& basis,
                  const RowSlopes& slopes,size_t i,F node){
    if(const auto* band=slopes.covering(cell)){
        const double a=band->at(i,cell),b=band->at(i,cell+1);
        if(std::isfinite(a)&&std::isfinite(b))
            return basis.v[0]*node(cell)+basis.v[1]*node(cell+1)+basis.d[0]*a+basis.d[1]*b;
    }
    return pchip_at(t,v,cell,node);
}
template<class F>
Jet jet_row(const Axis& t,Jet v,size_t cell,Jet local,double width,
            const RowSlopes& slopes,size_t i,F node){
    if(const auto* band=slopes.covering(cell)){
        const double a=band->at(i,cell),b=band->at(i,cell+1);
        if(std::isfinite(a)&&std::isfinite(b))
            return interp::cubic(node(cell),node(cell+1),a,b,local,width);
    }
    return interp::pchip_at(t,v,cell,[&](size_t j){return Jet(node(j));});
}
// The same table cell serves multiple exact query points in a Newton
// stencil. Cache its scalar Hermite nodes and slopes, never the query weights.
struct TemperatureRow {
    double a,b,da,db;
};
template<class F>
TemperatureRow temperature_row(const Axis& axis,size_t cell,size_t row,const SlopeBand* band,F node){
    const double a=node(cell),b=node(cell+1),h=axis[cell+1]-axis[cell];
    if(band){
        const double da=band->at(row,cell),db=band->at(row,cell+1);
        if(std::isfinite(da)&&std::isfinite(db))return {a,b,da,db};
    }
    const double secant=(b-a)/h;
    double da=secant,db=secant;
    if(cell>0)da=limited_row_slope(axis,cell,(a-node(cell-1))/(axis[cell]-axis[cell-1]),secant);
    if(cell+2<axis.size())db=limited_row_slope(axis,cell+1,secant,
        (node(cell+2)-b)/(axis[cell+2]-axis[cell+1]));
    return {a,b,da,db};
}
double potential_legacy_node(const DTGrid& g,size_t i,size_t j,int col){
    const size_t index=i*g.t.size()+j;
    if(col==2){
        if(!g.raw_log_ne.empty())return g.raw_log_ne[index];
        if(!g.log_ne.empty())return double(g.log_ne[index]);
        if(!g.legacy_nodes.empty())return double(g.legacy_nodes[index][2]);
        throw std::domain_error("EOS electron-fraction field unavailable");
    }
    if(!g.legacy_nodes.empty()){
        if(col>=3)throw std::domain_error("Entropy unavailable in legacy pack");
        return double(g.legacy_nodes[index][col]);
    }
    if(col==3){
        const double v=g.log_entropy[index];
        if(!std::isfinite(v))throw std::domain_error("Unusable EOS entropy node");
        return v;
    }
    const double v=g.independent_log[col][index];
    if(!std::isfinite(v))throw std::domain_error("Cannot reconstruct independent EOS node field");
    return v;
}
// Nearby composition columns of the coupled Jacobian query the same
// tabulated composition corners at identical thermodynamic coordinates.
template<class Grid,class F>
double cached_grid_value(const Grid& grid,double x,double y,int col,F evaluate){
    struct Entry{unsigned long long gen=0;const Grid* grid=nullptr;double x=0,y=0,value=0;int col=0;};
    static thread_local std::array<Entry,2048> cache;
    const auto gen=table_generation();
    const auto key=(reinterpret_cast<uintptr_t>(&grid)>>4) ^ interp::coordinate_key(x)
                 ^ (interp::coordinate_key(y)>>1) ^ (size_t(col)*233);
    auto& e=cache[key%cache.size()];
    if(e.gen==gen && e.grid==&grid && e.x==x && e.y==y && e.col==col)return e.value;
    const double v=evaluate();e={gen,&grid,x,y,v,col};return v;
}
double dt_field(const DTGrid& g,double q,double lt,int col,bool prepared=true){
    if(q<g.q.front()||q>g.q.back()||lt<g.t.front()||lt>g.t.back())
        throw std::domain_error("Point outside tabulated EOS grid");
    return cached_grid_value(g,q,lt,col,[&]{
        const size_t ti=g.t_search.cell(g.t,lt),qi=g.q_search.cell(g.q,q);
        const auto basis=hermite(frac(lt,g.t[ti],g.t[ti+1]),g.t[ti+1]-g.t[ti]);
        return pchip_at(g.q,q,qi,[&](size_t i){
            auto node=[&](size_t j){return potential_legacy_node(g,i,j,col);};
            return prepared?scalar_row(g.t,lt,ti,basis,g.slopes[col],i,node):
                pchip_at(g.t,lt,ti,node);
        });
    });
}
template<class Map,class Fn>double composition(const Map& tables,double x,Fn eval){
    if(tables.empty())throw std::domain_error("Empty composition table");
    if(tables.size()==1)return eval(tables.begin()->second);
    auto hi=tables.lower_bound(x);
    if(hi==tables.begin())return eval(hi->second);
    if(hi==tables.end())return eval(tables.rbegin()->second);
    if(hi->first==x)return eval(hi->second);
    auto lo=std::prev(hi);
    using It=typename Map::const_iterator;
    std::array<std::pair<It,double>,4> cache{};
    size_t used=0;
    auto value=[&](It it){
        for(size_t k=0;k<used;k++)
            if(cache[k].first==it)
                return cache[k].second;

        double result=eval(it->second);

        if(used<cache.size())
            cache[used++]={it,result};
        return result;
    };
    auto sec=[&](It a,It b){
        return (value(b)-value(a))/(b->first-a->first);
    };
    auto slope=[&](auto at){
        auto next=std::next(at);
        if(at==tables.begin())return sec(at,next);
        if(next==tables.end())return sec(std::prev(at),at);
        auto prev=std::prev(at);
        double l=sec(prev,at),r=sec(at,next);
        if(l*r<=0)return 0.;
        double hl=at->first-prev->first,hr=next->first-at->first;
        double w1=2*hr+hl,w2=hr+2*hl;
        return (w1+w2)/(w1/l+w2/r);
    };
    double h=hi->first-lo->first;
    auto b=hermite(frac(x,lo->first,hi->first),h);
    return b.v[0]*value(lo)+b.v[1]*value(hi)
         +b.d[0]*slope(lo)+b.d[1]*slope(hi);
}
template<class Map>
auto brackets(const Map& m,double x){
    using It=typename Map::const_iterator;
    struct Range {
        std::array<It,2> values{};
        size_t count=0;
        void push_back(It it){values[count++]=it;}
        auto begin() const {return values.begin();}
        auto end() const {return values.begin()+count;}
    } out;
    if(m.empty())return out;
    auto hi=m.lower_bound(x);
    if(hi==m.begin())out.push_back(hi);
    else if(hi==m.end())out.push_back(std::prev(m.end()));
    else if(hi->first==x)out.push_back(hi);
    else {out.push_back(std::prev(hi));out.push_back(hi);}
    return out;
}
double eos_smooth(double x);

double free_field(const FreeGrid& g,double q,double lt,int col,bool prepared){
    double w=eos_smooth(frac(lt,g.coarse.t.front(),g.fine.t.back()));
    if(w<=0)return dt_field(g.fine,q,lt,col,prepared);
    if(w>=1)return dt_field(g.coarse,q,lt,col,prepared);
    return lerp(dt_field(g.fine,q,lt,col,prepared),dt_field(g.coarse,q,lt,col,prepared),w);
}
template<class FamilyT,class F>double corner_min(const FamilyT& family,double x,double z,F fn){
    if(family.empty())return 0.;
    double w=1.;
    for(auto zi:brackets(family,z))
        for(auto xi:brackets(zi->second,x))
            w=std::min(w,fn(xi->second));
    return w;
}
double eos_smooth(double x){
    x=std::clamp(x,0.,1.);
    return x*x*x*(10.+x*(-15.+6.*x));
}

double edge_weight(double v,double lo,double hi,double width){
    return eos_smooth((v-lo)/width)*eos_smooth((hi-v)/width);
}

TablePotential blend_linear(const TablePotential& a,const TablePotential& b,double w){
    return {lerp(a.f,b.f,w),lerp(a.fq,b.fq,w),lerp(a.ft,b.ft,w),
            lerp(a.fqq,b.fqq,w),lerp(a.fqt,b.fqt,w),lerp(a.ftt,b.ftt,w),
            lerp(a.electron_fraction,b.electron_fraction,w)};
}
TablePotential blend_with_derivatives(const TablePotential& a,const TablePotential& b,
        double w,double wq,double wt,double wqq,double wqt,double wtt){
    const double df=b.f-a.f,dfq=b.fq-a.fq,dft=b.ft-a.ft;
    return {
        lerp(a.f,b.f,w),
        lerp(a.fq,b.fq,w)+wq*df,
        lerp(a.ft,b.ft,w)+wt*df,
        lerp(a.fqq,b.fqq,w)+2*wq*dfq+wqq*df,
        lerp(a.fqt,b.fqt,w)+wq*dft+wt*dfq+wqt*df,
        lerp(a.ftt,b.ftt,w)+2*wt*dft+wtt*df,
        lerp(a.electron_fraction,b.electron_fraction,w)
    };
}
struct QuinticWeights {
    size_t first,count;
    std::array<double,6> v{},d{},dd{};
};
QuinticWeights quintic_weights(const Axis& axis,const std::vector<Stencil>& st,size_t i,double val){
    const double h=axis[i+1]-axis[i],x=(val-axis[i])/h;
    QuinticWeights w{st[i].first,st[i+1].first+st[i+1].count-st[i].first};
    for(int side=0;side<2;side++){
        const double u=side?1-x:x, sign=side?-1.:1.,v=1-u;
        // Quintic Hermite cardinal bases for value, slope and curvature.
        const double b0=v*v*v*(1+3*u+6*u*u),b1=u*v*v*v*(1+3*u),b2=.5*u*u*v*v*v;
        const double d0=-30*u*u*v*v,d1=v*v*(1+2*u-15*u*u),d2=.5*u*v*v*(2-5*u);
        const double dd0=-60*u*v*(1-2*u),dd1=-12*u*v*(3-5*u),dd2=v*(1-8*u+10*u*u);
        const auto& s=st[i+side];
        const size_t node=i+side-w.first;
        w.v[node]+=b0;w.d[node]+=sign*d0/h;w.dd[node]+=dd0/(h*h);
        for(size_t k=0;k<s.count;k++){
            const size_t k0=s.first+k-w.first;
            w.v[k0]+=sign*h*b1*s.d1[k]+h*h*b2*s.d2[k];
            w.d[k0]+=d1*s.d1[k]+sign*h*d2*s.d2[k];
            w.dd[k0]+=sign*dd1/h*s.d1[k]+dd2*s.d2[k];
        }
    }
    return w;
}
TablePotential potential_grid(const DTGrid& g,double q,double lt,bool prepared=true){
    if(q<g.q.front()||q>g.q.back()||lt<g.t.front()||lt>g.t.back())
        throw std::domain_error("Point outside thermodynamic-potential EOS grid");
    const size_t i=g.q_search.cell(g.q,q),j=g.t_search.cell(g.t,lt),nt=g.t.size();
    TablePotential out{};
    const auto a=quintic_weights(g.q,g.qs,i,q),b=quintic_weights(g.t,g.ts,j,lt);
    auto potential_node=[&](size_t qi,size_t ti){
        const size_t k=qi*nt+ti;
        if(!g.potential[0].empty())return g.potential[0][k];
        const double t=std::pow(10.,g.t[ti]),rho=std::pow(10.,g.q[qi]+2*g.t[ti]-12.);
        const double h=std::pow(10.,g.independent_log[1][k])-std::pow(10.,g.t[ti]+g.log_entropy[k]);
        return h/t+rad*t*t*t/(3*rho);
    };
    const double origin=potential_node(i,j);
    out.f=origin;
    for(size_t k=0;k<a.count;k++)for(size_t l=0;l<b.count;l++){
        const double h=potential_node(a.first+k,b.first+l)-origin;
        out.f+=a.v[k]*b.v[l]*h;
        out.fq+=a.d[k]*b.v[l]*h;out.ft+=a.v[k]*b.d[l]*h;
        out.fqq+=a.dd[k]*b.v[l]*h;out.fqt+=a.d[k]*b.d[l]*h;out.ftt+=a.v[k]*b.dd[l]*h;
    }
    const auto basis=hermite(frac(lt,g.t[j],g.t[j+1]),g.t[j+1]-g.t[j]);
    const double logne=pchip_at(g.q,q,i,[&](size_t qi){
        auto node=[&](size_t ti){return g.raw_log_ne.empty()?double(g.log_ne[qi*nt+ti]):g.raw_log_ne[qi*nt+ti];};
        if(prepared)return scalar_row(g.t,lt,j,basis,g.slopes[2],qi,node);
        return pchip_at(g.t,lt,j,node);
    });
    out.electron_fraction=std::pow(10.,logne);
    constexpr double ln10=2.30258509299404568402;
    const double t=std::pow(10.,lt);
    out.ftt=t*(out.ftt+2*ln10*out.ft+ln10*ln10*out.f);
    out.fqt=t*(out.fqt+ln10*out.fq);
    out.ft=t*(out.ft+ln10*out.f);
    out.f*=t;out.fq*=t;out.fqq*=t;
    return out;
}
TablePotential free_potential_grid(const FreeGrid& g,double q,double lt,bool prepared){
    const double lo=g.coarse.t.front(),hi=g.fine.t.back();
    if(lt<=lo)return potential_grid(g.fine,q,lt,prepared);
    if(lt>=hi)return potential_grid(g.coarse,q,lt,prepared);
    const auto v=transition(lt,lo,hi);
    const double w=v.value,wt=v.dt,wtt=v.dtt;
    auto fine=potential_grid(g.fine,q,lt,prepared),coarse=potential_grid(g.coarse,q,lt,prepared);
    return blend_with_derivatives(fine,coarse,w,0.,wt,0.,0.,wtt);
}
template<class Map,class Fn>
TablePotential composition_linear(const Map& tables,double x,Fn eval){
    if(tables.empty())throw std::domain_error("Empty EOS composition table");
    auto hi=tables.lower_bound(x);
    if(hi==tables.begin())return eval(hi->second);
    if(hi==tables.end())return eval(tables.rbegin()->second);
    if(hi->first==x)return eval(hi->second);
    auto lo=std::prev(hi);
    return blend_linear(eval(lo->second),eval(hi->second),frac(x,lo->first,hi->first));
}
TableTherm therm_from_potential(const TablePotential& f,double rho,double t){
    constexpr double ln10=2.30258509299404568402;
    const double p=rho/ln10*f.fq;
    const double u=f.f-(f.ft-2*f.fq)/ln10;
    return {p,u+rad*std::pow(t,4)/rho,f.electron_fraction};
}
double free_weight_qt(const Tables& tab,double q,double lt,double x,double z){
    if(tab.free_eos.empty())return 0.;
    const double lr=q+2*lt-12;
    const double edge=corner_min(tab.free_eos,x,z,[&](const FreeGrid& g){
        return edge_weight(q,g.fine.q.front(),g.fine.q.back(),.40)*
               edge_weight(lt,g.fine.t.front(),g.coarse.t.back(),.30);
    });
    const double qcut=lerp(.5,-.5,eos_smooth((z-.3)/.1));
    const double lowq=eos_smooth(qcut-q);
    const double dilute=1-eos_smooth((lr+6.5)/1.);
    const double hot=eos_smooth((lt-6.2)/.3);
    const double allowed=1-(1-lowq)*(1-dilute)*(1-hot);
    return edge*allowed*(1-eos_smooth((lt-7.1)/.4));
}

// Derivatives of the independent EOS tables, without changing their values.
using interp::Jet;
using ThermFields=std::array<Jet,3>;

template<class Map,class F> auto composition_jet(const Map& m,double x,F f){
    if(m.empty())throw std::domain_error("empty composition grid");
    const auto hi=m.lower_bound(x);
    if(hi==m.begin())return f(hi->second);
    if(hi==m.end())return f(m.rbegin()->second);
    if(hi->first==x)return f(hi->second);

    const auto lo=std::prev(hi);
    const auto a=f(lo->second), b=f(hi->second);
    const double h=hi->first-lo->first;
    const bool have_left=lo!=m.begin(),have_right=std::next(hi)!=m.end();
    using Fields=std::decay_t<decltype(a)>;
    Fields left{},right{},out{};
    double hl=0.,hr=0.;
    if(have_left){
        const auto adjacent=std::prev(lo);
        left=f(adjacent->second);
        hl=lo->first-adjacent->first;
    }
    if(have_right){
        const auto adjacent=std::next(hi);
        right=f(adjacent->second);
        hr=adjacent->first-hi->first;
    }
    const interp::CubicWeights weights((x-lo->first)/h,h);
    for(size_t i=0;i<out.size();++i){
        const Jet central=(b[i]-a[i])/h;
        const Jet da=have_left?interp::slope((a[i]-left[i])/hl,central,hl,h):central;
        const Jet db=have_right?interp::slope(central,(right[i]-b[i])/hr,h,hr):central;
        out[i]=weights.at_fixed_coordinate(a[i],b[i],da,db);
    }
    return out;
}

ThermFields dt_fields_jet(const DTGrid& g,Jet q,Jet t,bool prepared){
    if(q.v<g.q.front()||q.v>g.q.back()||t.v<g.t.front()||t.v>g.t.back())
        throw std::domain_error("Point outside tabulated EOS grid");
    struct Entry {
        unsigned long long generation=0;
        const DTGrid* grid=nullptr;
        double q=0,t=0;
        ThermFields value{};
    };
    static thread_local std::array<Entry,1024> cache{};
    const auto gen=table_generation();
    const auto key=(reinterpret_cast<uintptr_t>(&g)>>4)^interp::coordinate_key(q.v)^(interp::coordinate_key(t.v)>>1);
    auto& e=cache[key%cache.size()];
    if(e.generation==gen&&e.grid==&g&&e.q==q.v&&e.t==t.v)return e.value;
    const size_t qi=g.q_search.cell(g.q,q.v),ti=g.t_search.cell(g.t,t.v);
    const double width=g.t[ti+1]-g.t[ti];
    const interp::CubicWeights weights(interp::clamp01((t-g.t[ti])/width),width);

    struct Stencil {
        unsigned long long generation=0;
        const DTGrid* grid=nullptr;
        size_t qi=0,ti=0;
        bool prepared=false;
        std::array<std::array<TemperatureRow,4>,3> rows{};
    };
    static thread_local std::array<Stencil,192> stencils{};
    const size_t slot=((reinterpret_cast<uintptr_t>(&g)>>4)*0x9e3779b1u+
        qi*0x85ebca6bu+ti*0xc2b2ae35u)%stencils.size();
    static_assert(sizeof(cache)+sizeof(stencils)<=2048*sizeof(Entry));
    auto& stencil=stencils[slot];
    const size_t first=qi>0?qi-1:0;
    if(stencil.generation!=gen||stencil.grid!=&g||stencil.qi!=qi||
       stencil.ti!=ti||stencil.prepared!=prepared){
        stencil.grid=nullptr;
        const size_t last=std::min(qi+2,g.q.size()-1);
        for(int col=0;col<3;++col){
            const auto* band=prepared?g.slopes[col].covering(ti):nullptr;
            for(size_t i=first;i<=last;++i){
                auto node=[&](size_t j){return potential_legacy_node(g,i,j,col);};
                stencil.rows[col][i-first]=temperature_row(g.t,ti,i,band,node);
            }
        }
        stencil.generation=gen;stencil.grid=&g;stencil.qi=qi;
        stencil.ti=ti;stencil.prepared=prepared;
    }
    const interp::PchipCell density(g.q,q,qi);
    ThermFields out;
    for(int col=0;col<int(out.size());++col)
        out[col]=density.evaluate(qi,[&](size_t i){
            const auto& row=stencil.rows[col][i-first];
            return weights.evaluate_nodes(row.a,row.b,row.da,row.db);
        });
    e={gen,&g,q.v,t.v,out};
    return out;
}

ThermFields free_fields_jet(const FreeGrid& g,Jet q,Jet t,bool prepared){
    const Jet w=interp::smooth5((t-g.coarse.t.front())/(g.fine.t.back()-g.coarse.t.front()));
    if(w.v<=0)return dt_fields_jet(g.fine,q,t,prepared);
    if(w.v>=1)return dt_fields_jet(g.coarse,q,t,prepared);
    const auto fine=dt_fields_jet(g.fine,q,t,prepared);
    const auto coarse=dt_fields_jet(g.coarse,q,t,prepared);
    ThermFields out;
    for(size_t i=0;i<out.size();++i)out[i]=(1-w)*fine[i]+w*coarse[i];
    return out;
}

template<class Map,class F> ThermDerivatives independent_derivatives(const Map& m,double rho,double temp,double x,double z,F f){
    constexpr double ln10=2.302585092994046;
    const Jet t(std::log10(temp),0,1),q(std::log10(rho)-2*t.v+12,1,0);
    const auto logarithms=composition_jet(m,z,[&](const auto& row){
        return composition_jet(row,x,[&](const auto& g){return f(g,q,t);});
    });
    const Jet p=interp::exp10(logarithms[0]),u=interp::exp10(logarithms[1]),ne=interp::exp10(logarithms[2]);
    return {{p.v,u.v,ne.v},p.q/(rho*ln10),(p.t-2*p.q)/(temp*ln10),u.q/(rho*ln10),(u.t-2*u.q)/(temp*ln10)};
}
double grid(const Kap& k,double r,double t){
    const size_t nt=k.t.size();
    return cached_grid_value(k,r,t,0,[&]{
        const size_t ri=k.r_search.cell(k.r,r),ti=k.t_search.cell(k.t,t);
        const auto basis=hermite(frac(t,k.t[ti],k.t[ti+1]),k.t[ti+1]-k.t[ti]);
        return pchip_at(k.r,r,ri,[&](size_t i){
            return scalar_row(k.t,t,ti,basis,k.slopes,i,[&](size_t j){return k.value[i*nt+j];});
        });
    });
}
bool valid_node(const Gas& gas){return gas.cp>0.;}
bool valid_node(const EntropyFields& entropy){
    return std::isfinite(entropy[0])&&std::isfinite(entropy[1])&&std::isfinite(entropy[2]);
}
template<class Fields>
void prepare_result_slopes(const DTGrid& g,std::vector<Fields>& slopes,
                           const std::vector<Fields>& nodes,table_detail::Budget& budget){
    if(nodes.empty())return;
    const auto& r=g.response;
    for(size_t i=0;i<g.q.size();++i){
        budget.check_cancelled();
        for(size_t j=r.first;j<r.first+r.count;++j){
            const size_t k=r.index(i,j);
            const auto& value=nodes[k];
            if(!valid_node(value))continue;
            const bool left=j>r.first&&valid_node(nodes[k-1]);
            const bool right=j+1<r.first+r.count&&valid_node(nodes[k+1]);
            const double inv_left=left?1./(g.t[j]-g.t[j-1]):0.;
            const double inv_right=right?1./(g.t[j+1]-g.t[j]):0.;
            for_each_field(slopes[k],[&](auto field){
                const double l=left?(field(value)-field(nodes[k-1]))*inv_left:0.;
                const double r=right?(field(nodes[k+1])-field(value))*inv_right:0.;
                // A missing neighbor ends that valid interpolation segment.
                const double slope=left&&right?limited_row_slope(g.t,j,l,r):(left?l:r);
                return std::isfinite(slope)?slope:0.;
            });
        }
    }
}
struct ResponseJob {
    DTGrid* grid;
    double x,z;
    size_t row_end;
};
void prepare_responses(Tables& tables,table_detail::Budget& budget){
    InitializeOnThread loading(tables);
    std::vector<ResponseJob> jobs;
    budget.report(TablePhase::thermo,0,true);
    std::uint64_t planned=0;
    size_t rows=0;
    const auto start_bytes=budget.resident();
    const bool with_entropy=tables.thermodynamically_consistent;
    if(budget.enabled()&&table_detail::thermo_response_enabled()){
        auto end=tables.extended_free?tables.free_eos.end():tables.free_eos.lower_bound(.08);
        for(int halo=0;halo<2&&end!=tables.free_eos.end();++halo)++end;
        // Admit nodes and their matching slopes together. Memory modes can
        // omit whole blocks, so any resident block uses the same interpolant.
        for(bool fine:{false,true})
            for(auto zi=tables.free_eos.begin();zi!=end;++zi)
                for(auto& row:zi->second){
                    budget.check_cancelled();
                    auto& g=fine?row.second.fine:row.second.coarse;
                    // At and above 7.5 the unchanged independent EOS is
                    // purely HELM, so these nodes cannot enter an X,Z table.
                    constexpr double helm_only=7.5;
                    if(g.t.front()>=helm_only||(!tables.extended_free&&g.t.back()<3.))continue;
                    auto& grid=g.response;
                    const size_t first_cell=tables.extended_free?0:bin(g.t,3.);
                    // One extra endpoint on either side supports the same
                    // nodal slope when a larger budget extends coverage.
                    grid.first=first_cell>0?first_cell-1:0;
                    const size_t last=std::min(g.t.size()-1,bin(g.t,helm_only)+2);
                    const size_t count=last-grid.first+1,n=g.q.size()*count;
                    const auto bytes=2*n*(sizeof(Gas)+(with_entropy?sizeof(EntropyFields):0));
                    if(!budget.extra_fits(bytes))continue;
                    try{
                        grid.nodes.resize(n);
                        grid.slopes.resize(n);
                        if(with_entropy){
                            const auto nan=std::numeric_limits<double>::quiet_NaN();
                            grid.entropy_results.resize(n,{nan,nan,nan});
                            grid.entropy_slopes.resize(n);
                        }
                    }catch(const std::bad_alloc&){
                        grid=ResponseGrid{};
                        continue;
                    }
                    grid.count=count;
                    const auto actual=grid.bytes();
                    if(actual>bytes&&!budget.extra_fits(actual)){
                        grid=ResponseGrid{};
                        continue;
                    }
                    budget.extra_allocated(actual);
                    planned+=n;
                    rows+=g.q.size();
                    jobs.push_back({&g,row.first,zi->first,rows});
                }
    }
    budget.report(TablePhase::thermo,0,true,0,planned);
    std::atomic<size_t> next{0},finished{0},valid{0},entropy_valid{0};
    std::atomic<bool> stop{false};
    std::mutex error_mutex;
    std::exception_ptr error;
    auto work=[&](bool inline_progress){
        InitializeOnThread context(tables);
        try{
            for(size_t line;(line=next.fetch_add(1,std::memory_order_relaxed))<rows;){
                if(stop.load(std::memory_order_relaxed))return;
                const auto job=std::upper_bound(jobs.begin(),jobs.end(),line,
                    [](size_t row,const ResponseJob& j){return row<j.row_end;});
                auto& g=*job->grid;
                auto& r=g.response;
                const auto qi=line-(job->row_end-g.q.size());
                size_t ok=0,entropy_ok=0;
                for(size_t j=r.first;j<r.first+r.count;++j){
                    if(stop.load(std::memory_order_relaxed))return;
                    const double lt=g.t[j],t=std::pow(10.,lt),rho=std::pow(10.,g.q[qi]+2*lt-12.);
                    auto& node=r.nodes[r.index(qi,j)];
                    try{
                        if(!table_detail::sample_thermo_result(rho,t,job->x,job->z,node))continue;
                        ++ok;
                        if(!r.entropy_results.empty()){
                            auto& e=r.entropy_results[r.index(qi,j)];
                            e=table_detail::sample_entropy_result(rho,t,job->x,job->z);
                            if(valid_node(e))++entropy_ok;
                        }
                    }catch(const std::domain_error&){
                        // Some source nodes lack a usable final EOS stencil.
                    }
                }
                valid.fetch_add(ok,std::memory_order_relaxed);
                entropy_valid.fetch_add(entropy_ok,std::memory_order_relaxed);
                const auto done=finished.fetch_add(r.count,std::memory_order_release)+r.count;
                if(inline_progress)
                    budget.report(TablePhase::thermo,static_cast<unsigned>(99*done/planned),false,done,planned);
            }
        }catch(...){
            std::lock_guard<std::mutex> lock(error_mutex);
            if(!error)error=std::current_exception();
            stop.store(true,std::memory_order_release);
        }
    };
    // The calling thread alone reports progress and calls the cancellation
    // callback, which may belong to a GUI or a JNI environment.
    if(rows){
        struct Workers {
            std::atomic<bool>& stop;
            std::vector<std::thread> pool;
            ~Workers(){
                stop.store(true,std::memory_order_release);
                for(auto& w:pool)w.join();
            }
        } workers{stop,{}};
        const auto n=std::min<size_t>(rows,std::clamp(std::thread::hardware_concurrency(),1u,32u));
        for(size_t i=0;i<n;++i){
            try{workers.pool.emplace_back(work,false);}
            catch(const std::system_error&){break;}
        }
        if(workers.pool.empty())work(true);
        while(!stop.load(std::memory_order_acquire)){
            const auto done=finished.load(std::memory_order_acquire);
            if(done==planned)break;
            budget.report(TablePhase::thermo,static_cast<unsigned>(99*done/planned),false,done,planned);
            std::this_thread::sleep_for(std::chrono::milliseconds(25));
        }
    }
    if(error)std::rethrow_exception(error);
    budget.report(TablePhase::thermo,100,true,finished.load(),planned);
    tables.memory.valid=valid.load();
    tables.memory.entropy_valid=entropy_valid.load();
    std::uint64_t slope_bytes=0;
    for(auto job:jobs){
        auto& r=job.grid->response;
        if(std::none_of(r.nodes.begin(),r.nodes.end(),[](const Gas& n){return valid_node(n);})){
            budget.release_precomputed(r.bytes());
            r=ResponseGrid{};
        }
        slope_bytes+=r.slopes.capacity()*sizeof(Gas)+r.entropy_slopes.capacity()*sizeof(EntropyFields);
    }
    tables.memory.response_interp=slope_bytes;
    tables.memory.response=budget.resident()-start_bytes-slope_bytes;

    const auto blocks=static_cast<std::uint64_t>(std::count_if(jobs.begin(),jobs.end(),
        [](const ResponseJob& j){return j.grid->response.count>0;}));
    std::uint64_t built=0;
    budget.report(TablePhase::thermo_cache,0,true,0,blocks);
    for(auto job:jobs){
        auto& g=*job.grid;
        auto& r=g.response;
        if(!r.count)continue;
        prepare_result_slopes(g,r.slopes,r.nodes,budget);
        prepare_result_slopes(g,r.entropy_slopes,r.entropy_results,budget);
        ++built;
        budget.report(TablePhase::thermo_cache,static_cast<unsigned>(99*built/blocks),false,built,blocks);
    }
    budget.report(TablePhase::thermo_cache,100,true,built,blocks);
}
void prepare_tables(Tables& tables,table_detail::Budget& budget){
    const auto mode=budget.mode();
    // Even the lowest preset includes the former Balanced OPAL/SCVH cache.
    const bool full_opal_range=mode>=PerformanceMode::balanced;
    tables.extended_free=mode>=PerformanceMode::balanced;
    auto& accounting=budget.cache_stats();
    const auto before_eos=budget.resident();
    size_t eos_done=0,eos_total=0;
    budget.report(TablePhase::eos,0,true);
    auto prepare_axis=[&](AxisSearch& search,const Axis& values){
        if(!search.hints.empty())return;
        const auto bytes=values.size()*sizeof(std::uint16_t);
        if(!budget.extra_fits(bytes)){budget.note_skip();return;}
        AxisSearch candidate;
        try{candidate.prepare(values);}catch(const std::bad_alloc&){budget.note_allocation_failure();return;}
        const auto actual=candidate.hints.capacity()*sizeof(std::uint16_t);
        if(actual>bytes&&!budget.extra_fits(actual)){budget.note_skip();return;}
        search=std::move(candidate);
        budget.extra_allocated(actual);
    };
    if(budget.enabled()){
        std::vector<DTGrid*> primary,extended;
        for(auto& row:tables.dt)for(auto& grid:row.second)primary.push_back(&grid.second);
        auto halo=tables.free_eos.lower_bound(.08);
        for(int i=0;i<2&&halo!=tables.free_eos.end();++i)++halo;
        for(auto it=tables.free_eos.begin();it!=tables.free_eos.end();++it)
            for(auto& row:it->second){
                auto& tier=it->first<.08 ? primary : extended;
                tier.push_back(&row.second.coarse);tier.push_back(&row.second.fine);
            }
        // The two composition halo rows remain eligible even in Low.
        if(!full_opal_range){
            extended.clear();
            for(auto it=tables.free_eos.lower_bound(.08);it!=halo;++it)
                for(auto& row:it->second){
                    primary.push_back(&row.second.coarse);primary.push_back(&row.second.fine);
                }
        }
        eos_total=primary.size()+(full_opal_range?primary.size()+extended.size():0);
        tables.memory.eos_eligible=0;
        auto prepare_eos=[&](DTGrid& g,bool expand,bool count_domain){
            prepare_axis(g.q_search,g.q);prepare_axis(g.t_search,g.t);
            const int first=potential_requested()?2:0;
            const int fields=potential_requested()?3:(full_opal_range&&!g.log_entropy.empty()?4:3);
            for(int col=first;col<fields;++col){
                const auto& values=g.independent_log[std::min(col,1)];
                if(col<2&&!values.empty()&&std::any_of(values.begin(),values.end(),
                        [](double value){return !std::isfinite(value);}))continue;
                auto node=[&](size_t i,size_t j){return potential_legacy_node(g,i,j,col);};
                auto& bands=g.slopes[col].bands;
                if(count_domain){
                    const size_t eligible=full_opal_range?g.t.size()-1:
                        (g.t.back()>=3.&&g.t.front()<=9.?bin(g.t,9.)+1-bin(g.t,3.):0);
                    tables.memory.eos_eligible+=g.q.size()*eligible;
                }
                auto fill=[&](size_t band,size_t lo,size_t hi,bool prefer_hot){
                    auto& cache=bands[band];
                    if(cache.count)return;
                    prepare_slopes(cache,g.t,g.q.size(),lo,hi,prefer_hot,budget,node);
                    if(cache.count)tables.memory.eos_covered+=g.q.size()*(cache.count-1);
                };
                if(!expand){
                    if(g.t.back()>=3.&&g.t.front()<=9.)fill(0,bin(g.t,3.),bin(g.t,9.)+1,false);
                }else if(bands[0].count){
                    fill(1,0,bands[0].first,true);
                    fill(2,bands[0].first+bands[0].count-1,g.t.size()-1,false);
                }else fill(0,0,g.t.size()-1,false);
            }
            ++eos_done;
            accounting.eos_interp=tables.memory.eos_interp+budget.resident()-before_eos;
            accounting.eos_eligible=tables.memory.eos_eligible;
            accounting.eos_covered=tables.memory.eos_covered;
            budget.report(TablePhase::eos,static_cast<unsigned>(99*eos_done/eos_total),false,eos_done,eos_total);
        };
        budget.report(TablePhase::eos,0,true,0,eos_total);
        for(auto* g:primary)prepare_eos(*g,false,true);
        if(full_opal_range){
            for(auto* g:primary)prepare_eos(*g,true,false);
            for(auto* g:extended)prepare_eos(*g,true,true);
            prepare_axis(tables.d_search,tables.d);
            prepare_axis(tables.t_search,tables.t);
        }
    }
    tables.memory.eos_interp+=budget.resident()-before_eos;
    budget.report(TablePhase::eos,100,true,eos_done,eos_total);
    const auto before_kap=budget.resident();
    size_t kap_done=0,kap_total=0;
    budget.report(TablePhase::kap,0,true);
    if(budget.enabled()){
        const std::array<Family*,4> families{
            &tables.hot[0],&tables.cool[0],&tables.hot[1],&tables.cool[1]};
        for(const auto* family:families)for(const auto& row:*family)kap_total+=row.second.size();
        budget.report(TablePhase::kap,0,true,0,kap_total);
        for(auto* family:families)for(auto& row:*family)for(auto& item:row.second){
            auto& k=item.second;
            prepare_axis(k.r_search,k.r);
            prepare_axis(k.t_search,k.t);
            prepare_slopes(k.slopes.bands[0],k.t,k.r.size(),0,k.t.size()-1,false,budget,
                           [&](size_t i,size_t j){return k.value[i*k.t.size()+j];});
            ++kap_done;
            accounting.kap_interp=tables.memory.kap_interp+budget.resident()-before_kap;
            budget.report(TablePhase::kap,static_cast<unsigned>(99*kap_done/kap_total),false,kap_done,kap_total);
        }
    }
    tables.memory.kap_interp+=budget.resident()-before_kap;
    budget.report(TablePhase::kap,100,true,kap_done,kap_total);
}

}
void load_tables(const std::string& path,TableMemoryCheck check,const TableOptions& options){
    if(path.empty())throw std::runtime_error("Explodev .s4 pack required");
    table_detail::Budget budget(options);
    budget.report(TablePhase::loading,0,true);
    Reader in(path,std::move(check),budget);char magic[8];in.file.read(magic,8);
    bool v7=std::string(magic,8)=="S4\x4d\x45\x53\x41" "07";
    bool v6=std::string(magic,8)=="S4\x4d\x45\x53\x41" "06";
    bool v5=std::string(magic,8)=="S4\x4d\x45\x53\x41" "05";
    uint32_t profile_flags=0;
    if(v7){
        auto layout=in.scalar<uint32_t>();profile_flags=in.scalar<uint32_t>();
        if((layout!=5&&layout!=6)||(profile_flags!=5&&profile_flags!=7))throw std::runtime_error("Invalid S4 table v7 layout/profile");
        v5=layout==5;v6=layout==6;
    }
    bool dual=v5||v6;
    bool v4=std::string(magic,8)=="S4\x4d\x45\x53\x41" "04";
    bool v3=std::string(magic,8)=="S4\x4d\x45\x53\x41" "03";
    if(!dual && !v4 && !v3)throw std::runtime_error("Rebuild pack with Explodev Stage6 table_pack.py");
    auto set=std::make_unique<Tables>();set->thermodynamically_consistent=dual;
    const auto before_helm=budget.resident();
    auto nd=in.count(4096,2),nt=in.count(2048,2);
    set->d=in.axis(nd);set->t=in.axis(nt);set->free=in.values(size_t(4)*nd*nt);
    set->memory.eos_raw=budget.resident()-before_helm;
    if(in.count(49,49)!=49)throw std::runtime_error("Invalid expanded rate count");
    in.before_allocate(49*sizeof(std::vector<std::array<double,7>>));
    set->rates.resize(49);
    for(auto& chan:set->rates){
        auto n=in.count(100);
        in.before_allocate(n*sizeof(std::array<double,7>));
        chan.resize(n);
        for(auto& term:chan)for(double& coefficient:term){
            coefficient=in.scalar<double>();
            if(!std::isfinite(coefficient))throw std::runtime_error("Nonfinite table data");
        }
    }
    const auto before_opacity=budget.resident();
    set->hot[0]=in.family(1);set->cool[0]=in.family(1);
    if(dual){
        set->hot[1]=in.family(v7?0:1);set->cool[1]=in.family(v7?0:1);
        if(set->hot[1].empty()!=set->cool[1].empty())throw std::runtime_error("Incomplete A09 family");
        if(v7&&bool(profile_flags&2)==set->hot[1].empty())throw std::runtime_error("S4 table v7 profile contradicts A09 sections");
    }
    set->memory.kap_raw=budget.resident()-before_opacity;
    const auto before_dt=budget.resident();
    auto count=in.count(512);
    for(unsigned k=0;k<count;k++){
        double x=in.scalar<double>(),z=in.scalar<double>();
        if(!(x>=0 && x<=1 && z>=0 && z<=1))throw std::runtime_error("Invalid EOS composition");
        auto g=in.dtgrid(v5,v6,true);
        if(!set->dt[z].emplace(x,std::move(g)).second)throw std::runtime_error("Duplicate EOS composition");
    }
    if(v4||dual){
        auto n=in.count(512);
        for(unsigned k=0;k<n;k++){
            double x=in.scalar<double>(),z=in.scalar<double>();
            if(!(x>=0&&x<=1&&z>=0&&z<=1))throw std::runtime_error("Invalid FreeEOS composition");
            FreeGrid g{in.dtgrid(v5,v6),in.dtgrid(v5,v6)};
            if(std::abs(g.coarse.q.front()-g.fine.q.front())>1e-6 ||
               std::abs(g.coarse.q.back()-g.fine.q.back())>1e-6 ||
               !(g.fine.t.front()<g.coarse.t.front() && g.coarse.t.front()<g.fine.t.back() && g.fine.t.back()<g.coarse.t.back()))
                throw std::runtime_error("Invalid FreeEOS fine/coarse overlap");
            if(!set->free_eos[z].emplace(x,std::move(g)).second)throw std::runtime_error("Duplicate FreeEOS composition");
        }
    }
    set->memory.eos_raw+=budget.resident()-before_dt-in.eos_stencils_bytes;
    set->memory.eos_interp=in.eos_stencils_bytes;
    const auto before_conduction=budget.resident();
    if(v7){
        char tag[8];in.file.read(tag,8);
        const std::string conduction_tag(tag,8);
        if(conduction_tag!="S4COND02" && conduction_tag!="S4COND03")
            throw std::runtime_error("Missing or unsupported embedded conductive opacity section");
        const bool native_conduction = conduction_tag=="S4COND03";
        auto nz=in.count(64,native_conduction?4:2),nr=in.count(1024,native_conduction?4:2),nt=in.count(1024,native_conduction?4:2);
        size_t n=size_t(nz)*nr*nt;
        if(n>8000000)throw std::runtime_error("Embedded conduction grid too large");
        auto z=in.axis(nz),r=in.axis(nr),t=in.axis(nt),k=in.values(n);
        if(native_conduction){
            set->memory.kap_interp=3*n*sizeof(double);
            budget.base_allocate(set->memory.kap_interp);
        }
        if(in.file.rdbuf()->sgetc()!=std::char_traits<char>::eof())throw std::runtime_error("Trailing pack data");
        if(native_conduction)
            install_native_conduction(std::move(z),std::move(r),std::move(t),std::move(k));
        else
            install_conductive_opacity(std::move(z),std::move(r),std::move(t),std::move(k));
    }else{
        if(in.file.rdbuf()->sgetc()!=std::char_traits<char>::eof())throw std::runtime_error("Trailing pack data");
        load_conductive_opacity(path);
    }
    set->memory.kap_raw+=budget.resident()-before_conduction-set->memory.kap_interp;
    auto& accounting=budget.cache_stats();
    accounting.eos_raw=set->memory.eos_raw;
    accounting.eos_interp=set->memory.eos_interp;
    accounting.kap_raw=set->memory.kap_raw;
    accounting.kap_interp=set->memory.kap_interp;
    budget.report(TablePhase::loading,100,true);
    budget.finish_loading();
    set->id=generation.fetch_add(1,std::memory_order_relaxed)+1;
    const auto start_precompute=budget.elapsed();
    prepare_tables(*set,budget);
    const bool experimental_results=table_detail::thermo_response_enabled();
    if(experimental_results)prepare_responses(*set,budget);
    if(!experimental_results){
        // Runtime memoization is independent of the optional precomputed tables.
        constexpr size_t min_entries=8192;
        for(size_t entries=8192*16;entries>=min_entries;entries/=2){
            budget.check_cancelled();
            try{set->exact_thermo.allocate(entries);}
            catch(const std::bad_alloc&){continue;}
            const auto bytes=entries*table_detail::ExactThermoCache::entry_bytes();
            budget.base_allocate(bytes);
            set->memory.exact_thermo=bytes;
            break;
        }
    }
    accounting.thermo=set->memory.response+set->memory.exact_thermo;
    accounting.thermo_interp=set->memory.response_interp;
    set->memory.total=budget.resident();
    set->memory.seconds=budget.elapsed();
    set->memory.precompute_seconds=set->memory.seconds-start_precompute;
    budget.report(TablePhase::ready,100,true);
    reset_eos_diagnostics();
    data=std::shared_ptr<const Tables>(std::move(set));
    attached_data.reset();
    selected_opacity_family.store(0,std::memory_order_release);

}

TableHandle share_tables(){return data;}
void attach_tables(const TableHandle& handle){attached_data=handle;}
void unload_tables(){
    attached_data.reset();
    data.reset();
    unload_conductive_opacity();
}
bool lookup_exact_thermo(double rho,double t,const Mix& y,Gas& out){
    const auto* tab=active_data();
    return tab&&tab->exact_thermo.get(rho,t,y,out);
}
void store_exact_thermo(double rho,double t,const Mix& y,const Gas& out){
    if(const auto* tab=active_data())tab->exact_thermo.put(rho,t,y,out);
}
unsigned long long table_generation(){const auto* tab=active_data();return tab?tab->id:0;}
bool tables_active(){return active_data()!=nullptr;}
bool full_network_tables(){const auto* tab=active_data();return tab && tab->rates.size()==49;}
template<bool Third> HelmPotential helm_impl(double d,double t,std::array<double,4>* third,bool* smooth){
    const auto* tab=active_data();
    if(!tab)throw std::runtime_error("Explodev .s4 pack required");
    if(d<tab->d.front()||d>tab->d.back()||t<tab->t.front()||t>tab->t.back())
        throw std::domain_error("HELM point outside table");
    auto i=tab->d_search.cell(tab->d,d),j=tab->t_search.cell(tab->t,t);
    const size_t nd=tab->d.size();
    auto a=hermite((d-tab->d[i])/(tab->d[i+1]-tab->d[i]),tab->d[i+1]-tab->d[i]);
    auto b=hermite((t-tab->t[j])/(tab->t[j+1]-tab->t[j]),tab->t[j+1]-tab->t[j]);
    HelmPotential out{};
    double dv3[2]{},dd3[2]{},tv3[2]{},td3[2]{};
    if constexpr(Third){
        const double hd=tab->d[i+1]-tab->d[i],ht=tab->t[j+1]-tab->t[j];
        *smooth=std::min(d-tab->d[i],tab->d[i+1]-d)>2e-5*d&&std::min(t-tab->t[j],tab->t[j+1]-t)>2e-5*t;
        dv3[0]=12/(hd*hd*hd);dv3[1]=-dv3[0];dd3[0]=dd3[1]=6/(hd*hd);
        tv3[0]=12/(ht*ht*ht);tv3[1]=-tv3[0];td3[0]=td3[1]=6/(ht*ht);
        *third={};
    }
    for(int k=0;k<2;k++)for(int l=0;l<2;l++){
        const auto* p=&tab->free[4*((j+l)*nd+i+k)];
        const double f=p[0],fd=p[1],ft=p[2],fdt=p[3];
        out.f   += a.v[k]*b.v[l]*f + a.d[k]*b.v[l]*fd + a.v[k]*b.d[l]*ft + a.d[k]*b.d[l]*fdt;
        out.fd  += a.dv[k]*b.v[l]*f + a.dd[k]*b.v[l]*fd + a.dv[k]*b.d[l]*ft + a.dd[k]*b.d[l]*fdt;
        out.ft  += a.v[k]*b.dv[l]*f + a.d[k]*b.dv[l]*fd + a.v[k]*b.dd[l]*ft + a.d[k]*b.dd[l]*fdt;
        out.fdd += a.d2v[k]*b.v[l]*f + a.d2d[k]*b.v[l]*fd + a.d2v[k]*b.d[l]*ft + a.d2d[k]*b.d[l]*fdt;
        out.fdt += a.dv[k]*b.dv[l]*f + a.dd[k]*b.dv[l]*fd + a.dv[k]*b.dd[l]*ft + a.dd[k]*b.dd[l]*fdt;
        out.ftt += a.v[k]*b.d2v[l]*f + a.d[k]*b.d2v[l]*fd + a.v[k]*b.d2d[l]*ft + a.d[k]*b.d2d[l]*fdt;
        if constexpr(Third){
            (*third)[0]+=dv3[k]*b.v[l]*f+dd3[k]*b.v[l]*fd+dv3[k]*b.d[l]*ft+dd3[k]*b.d[l]*fdt;
            (*third)[1]+=a.d2v[k]*b.dv[l]*f+a.d2d[k]*b.dv[l]*fd+a.d2v[k]*b.dd[l]*ft+a.d2d[k]*b.dd[l]*fdt;
            (*third)[2]+=a.dv[k]*b.d2v[l]*f+a.dd[k]*b.d2v[l]*fd+a.dv[k]*b.d2d[l]*ft+a.dd[k]*b.d2d[l]*fdt;
            (*third)[3]+=a.v[k]*tv3[l]*f+a.d[k]*tv3[l]*fd+a.v[k]*td3[l]*ft+a.d[k]*td3[l]*fdt;
        }
    }
    return out;
}
HelmPotential helm_potential(double d,double t){return helm_impl<false>(d,t,nullptr,nullptr);}
bool helm_potential_third(double d,double t,HelmPotential& value,std::array<double,4>& third){bool smooth=false;value=helm_impl<true>(d,t,&third,&smooth);return smooth;}
Electrons helm_electrons(double d,double t){
    auto f=helm_potential(d,t);
    return {d*d*f.fd,f.f-t*f.ft};
}

bool thermodynamically_consistent_tables(){
    const auto* tab=active_data();
    if(!tab || !tab->thermodynamically_consistent)return false;
    return potential_requested();
}
TablePotential dt_potential(double rho,double t,double x,double z){
    const auto* tab=active_data();
    if(!tab || !tab->thermodynamically_consistent)
        throw std::runtime_error("Helmholtz EOS potential requires S4 table v5 or S4 table v6");
    const double lt=std::log10(t),q=std::log10(rho)-2*lt+12;
    return composition_linear(tab->dt,z,[&](const auto& row){
        return composition_linear(row,x,[&](const DTGrid& g){return potential_grid(g,q,lt);});
    });
}
TableTherm dt_therm(double rho,double t,double x,double z){
    const auto* tab=active_data();
    if(!tab)throw std::runtime_error("Explodev .s4 pack required");
    if(tab->thermodynamically_consistent && thermodynamically_consistent_tables())
        return therm_from_potential(dt_potential(rho,t,x,z),rho,t);
    const double lt=std::log10(t),q=std::log10(rho)-2*lt+12;
    auto field=[&](int col){return composition(tab->dt,z,[&](const auto& row){
        return composition(row,x,[&](const DTGrid& g){return dt_field(g,q,lt,col);});
    });};
    return {std::pow(10.,field(0)),std::pow(10.,field(1)),std::pow(10.,field(2))};
}

namespace {
bool contains(const DTGrid& g,double q,double t){
    return q>=g.q.front()&&q<=g.q.back()&&t>=g.t.front()&&t<=g.t.back();
}
}
bool has_free_eos(){const auto* tab=active_data();return tab && !tab->free_eos.empty();}
bool opal_available(double rho,double t,double x,double z){
    const auto* tab=active_data();
    if(!tab)return false;
    double lt=std::log10(t),q=std::log10(rho)-2*lt+12;
    return corner_min(tab->dt,x,z,[&](const DTGrid& g){return contains(g,q,lt)?1.:0.;})>0;
}
// A C2 partition of unity. Derivatives are with respect to q and log10(T).
BlendDerivatives transition(double v,double lo,double hi,double q,double t){
    if(v<=lo)return {};
    if(v>=hi)return {1,0,0,0,0,0};
    const double w=hi-lo,x=(v-lo)/w,y=1-x;
    const double d=30*x*x*y*y/w,dd=60*x*y*(1-2*x)/(w*w);
    return {x*x*x*(10+x*(-15+6*x)),d*q,d*t,dd*q*q,dd*q*t,dd*t*t};
}
namespace {
BlendDerivatives complement(BlendDerivatives a){
    return {1-a.value,-a.dq,-a.dt,-a.dqq,-a.dqt,-a.dtt};
}
BlendDerivatives product(BlendDerivatives a,BlendDerivatives b){
    return {a.value*b.value,a.dq*b.value+a.value*b.dq,a.dt*b.value+a.value*b.dt,
        a.dqq*b.value+2*a.dq*b.dq+a.value*b.dqq,
        a.dqt*b.value+a.dq*b.dt+a.dt*b.dq+a.value*b.dqt,
        a.dtt*b.value+2*a.dt*b.dt+a.value*b.dtt};
}
}
BlendDerivatives free_eos_weight_derivatives(double rho,double t,double x,double z){
    const auto* tab=active_data();
    if(!tab||tab->free_eos.empty())return {};
    const double lt=std::log10(t),lr=std::log10(rho),q=lr-2*lt+12;
    double qlo=-INFINITY,qhi=INFINITY,tlo=-INFINITY,thi=INFINITY;
    for(auto zi:brackets(tab->free_eos,z))for(auto xi:brackets(zi->second,x)){
        const auto& g=xi->second;
        qlo=std::max(qlo,g.fine.q.front());qhi=std::min(qhi,g.fine.q.back());
        tlo=std::max(tlo,g.fine.t.front());thi=std::min(thi,g.coarse.t.back());
    }
    auto edge=product(transition(q,qlo,qlo+.40,1,0),complement(transition(q,qhi-.40,qhi,1,0)));
    edge=product(edge,product(transition(lt,tlo,tlo+.30),complement(transition(lt,thi-.30,thi))));
    const double qcut=lerp(.5,-.5,eos_smooth((z-.3)/.1));
    auto excluded=product(transition(q,qcut-1,qcut,1,0),transition(lr,-6.5,-5.5,1,2));
    excluded=product(excluded,complement(transition(lt,6.2,6.5)));
    return product(product(edge,complement(excluded)),complement(transition(lt,7.1,7.5)));
}
double free_eos_weight(double rho,double t,double x,double z){
    const auto* tab=active_data();
    if(!tab||tab->free_eos.empty())return 0.;
    const double lt=std::log10(t),q=std::log10(rho)-2*lt+12;
    return free_weight_qt(*tab,q,lt,x,z);
}
TablePotential free_eos_potential(double rho,double t,double x,double z){
    const auto* tab=active_data();
    if(!tab || !tab->thermodynamically_consistent || tab->free_eos.empty())
        throw std::domain_error("FreeEOS Helmholtz potential unavailable");
    const double lt=std::log10(t),q=std::log10(rho)-2*lt+12;
    return composition_linear(tab->free_eos,z,[&](const auto& row){
        return composition_linear(row,x,[&](const FreeGrid& g){return free_potential_grid(g,q,lt,prepared_free(*tab,lt,z));});
    });
}
TableTherm free_eos_therm(double rho,double t,double x,double z){
    const auto* tab=active_data();
    if(!tab || tab->free_eos.empty())throw std::domain_error("FreeEOS unavailable");
    if(tab->thermodynamically_consistent && thermodynamically_consistent_tables())
        return therm_from_potential(free_eos_potential(rho,t,x,z),rho,t);
    const double lt=std::log10(t),q=std::log10(rho)-2*lt+12;
    auto field=[&](int col){return composition(tab->free_eos,z,[&](const auto& row){
        return composition(row,x,[&](const FreeGrid& g){return free_field(g,q,lt,col,prepared_free(*tab,lt,z));});
    });};
    return {std::pow(10.,field(0)),std::pow(10.,field(1)),std::pow(10.,field(2))};
}

ThermDerivatives dt_therm_derivatives(double rho,double t,double x,double z){
    const auto* tab=active_data();if(!tab)throw std::runtime_error("EOS pack required");
    return independent_derivatives(tab->dt,rho,t,x,z,[](const DTGrid& g,Jet q,Jet t){return dt_fields_jet(g,q,t,true);});
}
ThermDerivatives free_eos_therm_derivatives(double rho,double t,double x,double z){
    const auto* tab=active_data();if(!tab)throw std::runtime_error("EOS pack required");
    return independent_derivatives(tab->free_eos,rho,t,x,z,[&](const FreeGrid& g,Jet q,Jet t){return free_fields_jet(g,q,t,prepared_free(*tab,t.v,z));});
}
BlendDerivatives independent_free_weight(double rho,double temp,double x,double z){
    const auto* tab=active_data();if(!tab||tab->free_eos.empty())return {};
    Jet t(std::log10(temp),0,1),q(std::log10(rho)-2*t.v+12,1,0),lr=q+2*t-12;
    Jet edge=1;
    auto ew=[](Jet a,double lo,double hi,double width){return interp::smooth5((a-lo)/width)*interp::smooth5((hi-a)/width);};
    for(auto zi:brackets(tab->free_eos,z))for(auto xi:brackets(zi->second,x)){
        const auto& g=xi->second;Jet w=ew(q,g.fine.q.front(),g.fine.q.back(),.40)*ew(t,g.fine.t.front(),g.coarse.t.back(),.30);
        if(w.v<edge.v)edge=w;
    }
    const double qcut=lerp(.5,-.5,eos_smooth((z-.3)/.1));
    Jet w=edge*(1-(1-interp::smooth5(qcut-q))*interp::smooth5(lr+6.5)*(1-interp::smooth5((t-6.2)/.3)))*(1-interp::smooth5((t-7.1)/.4));
    return {w.v,w.q,w.t,0,0,0};
}
double table_entropy(bool free,double rho,double t,double x,double z){
    const auto* tab=active_data();
    if(!tab || !tab->thermodynamically_consistent || potential_requested())
        throw std::domain_error("Independent entropy requires S4 table v5 or S4 table v6 node data");
    const double lt=std::log10(t),q=std::log10(rho)-2*lt+12;
    if(free)return std::pow(10.,composition(tab->free_eos,z,[&](const auto& row){
        return composition(row,x,[&](const FreeGrid& g){return free_field(g,q,lt,3,prepared_free(*tab,lt,z));});}));
    return std::pow(10.,composition(tab->dt,z,[&](const auto& row){
        return composition(row,x,[&](const DTGrid& g){return dt_field(g,q,lt,3);});}));
}

EntropyResponse table_entropy_response(bool free,double rho,double temp,double x,double z){
    const auto* tab=active_data();
    if(!tab||!tab->thermodynamically_consistent||potential_requested())
        throw std::domain_error("Independent entropy requires S4 table v5 or S4 table v6 node data");
    constexpr double ln10=2.302585092994046;
    const Jet t(std::log10(temp),0,1),q(std::log10(rho)-2*t.v+12,1,0);
    auto field=[&](const DTGrid& g){
        if(!contains(g,q.v,t.v))throw std::domain_error("Point outside entropy grid");
        const auto qi=g.q_search.cell(g.q,q.v),ti=g.t_search.cell(g.t,t.v);
        const double h=g.t[ti+1]-g.t[ti];
        const auto local=interp::clamp01((t-g.t[ti])/h);
        return interp::pchip_at(g.q,q,qi,[&](size_t i){
            return jet_row(g.t,t,ti,local,h,g.slopes[3],i,
                [&](size_t j){return potential_legacy_node(g,i,j,3);});
        });
    };
    Jet s;
    if(free){
        s=composition_jet(tab->free_eos,z,[&](const auto& row){
            return composition_jet(row,x,[&](const FreeGrid& g){
                const auto w=interp::smooth5((t-g.coarse.t.front())/(g.fine.t.back()-g.coarse.t.front()));
                Jet a;
                if(w.v<=0)a=field(g.fine);
                else if(w.v>=1)a=field(g.coarse);
                else{
                    const auto l=field(g.fine);
                    a=l+(field(g.coarse)-l)*w;
                }
                return std::array<Jet,1>{a};
            });
        })[0];
    }else{
        s=composition_jet(tab->dt,z,[&](const auto& row){
            return composition_jet(row,x,[&](const DTGrid& g){
                return std::array<Jet,1>{field(g)};
            });
        })[0];
    }
    s=interp::exp10(s);
    return {s.v,(s.t-2*s.q)/(temp*ln10),s.q/(rho*ln10)};
}

namespace {
template<class Fields>
void blend_result(Fields& out,const Fields& a,const Fields& b,double w){
    for_each_field(out,[&](auto field){return lerp(field(a),field(b),w);});
}
template<class Fields>
bool response_at_grid(const DTGrid& g,double q,double t,Fields& out,bool& at_node){
    const auto& r=g.response;
    if(!r.count||!contains(g,q,t)||t<g.t[r.first]||t>g.t[r.first+r.count-1])return false;
    const auto& nodes=[&]() -> const std::vector<Fields>& {
        if constexpr(std::is_same_v<Fields,Gas>)return r.nodes;
        else return r.entropy_results;
    }();
    const auto& slopes=[&]() -> const std::vector<Fields>& {
        if constexpr(std::is_same_v<Fields,Gas>)return r.slopes;
        else return r.entropy_slopes;
    }();
    if(nodes.empty())return false;
    const auto qi=g.q_search.cell(g.q,q);
    const auto ti=std::min(g.t_search.cell(g.t,t),r.first+r.count-2);
    const double fq=frac(q,g.q[qi],g.q[qi+1]),ft=frac(t,g.t[ti],g.t[ti+1]);
    const auto basis=hermite(ft,g.t[ti+1]-g.t[ti]);
    auto interpolate_row=[&](size_t i,Fields& result){
        const auto k=r.index(i,ti);
        const auto& a=nodes[k];
        const auto& b=nodes[k+1];
        if(ft==0.){result=a;return valid_node(a);}
        if(ft==1.){result=b;return valid_node(b);}
        at_node=false;
        if(!valid_node(a)||!valid_node(b))return false;
        for_each_field(result,[&](auto field){
            return basis.v[0]*field(a)+basis.v[1]*field(b)+
                basis.d[0]*field(slopes[k])+basis.d[1]*field(slopes[k+1]);
        });
        return true;
    };
    if(fq==0.)return interpolate_row(qi,out);
    if(fq==1.)return interpolate_row(qi+1,out);
    at_node=false;
    Fields a{},b{};
    if(!interpolate_row(qi,a)||!interpolate_row(qi+1,b))return false;
    blend_result(out,a,b,fq);
    return true;
}
template<class Map,class Eval,class Fields>
bool interpolate_response_composition(const Map& map,double x,Eval evaluate,Fields& out,bool& at_node){
    const auto ends=brackets(map,x);
    if(ends.count==0)return false;
    if(ends.count==1){
        at_node=at_node&&x==ends.values[0]->first;
        return evaluate(ends.values[0]->second,out);
    }
    at_node=false;
    const auto lo=ends.values[0],hi=ends.values[1];
    Fields a{},b{};
    if(!evaluate(lo->second,a)||!evaluate(hi->second,b))return false;
    blend_result(out,a,b,frac(x,lo->first,hi->first));
    return true;
}
template<class Fields>
ResultMiss lookup_result(double rho,double t,double x,double z,Fields& out,bool& at_node){
    const auto* tab=active_data();
    if(!tab||!tab->memory.valid)return ResultMiss::unavailable;
    if(!(rho>0.&&t>0.&&std::isfinite(rho)&&std::isfinite(t)&&std::isfinite(x)&&std::isfinite(z)))
        return ResultMiss::outside;
    const double lt=std::log10(t),q=std::log10(rho)-2*lt+12;
    if(!prepared_free(*tab,lt,z))return ResultMiss::outside;

    // A final result packed on X,Z cannot represent the live isotope
    // dependence of HELM. This is a domain decision, independent of the
    // returned field values. No original EOS evaluation is made on a hit.
    if(!table_detail::thermo_result_composition_only(rho,t,lt,x,z))
        return ResultMiss::incompatible;
    at_node=true;
    bool in_grid=false;
    const bool ok=interpolate_response_composition(tab->free_eos,z,[&](const auto& row,Fields& zvalue){
        return interpolate_response_composition(row,x,[&](const FreeGrid& g,Fields& xvalue){
            const double weight=eos_smooth(frac(lt,g.coarse.t.front(),g.fine.t.back()));
            in_grid=in_grid||(weight<1.&&contains(g.fine,q,lt))||(weight>0.&&contains(g.coarse,q,lt));
            if(weight<=0.)return response_at_grid(g.fine,q,lt,xvalue,at_node);
            if(weight>=1.)return response_at_grid(g.coarse,q,lt,xvalue,at_node);
            // Both surfaces sample the already mixed EOS. Use the original
            // fine/coarse temperature transition to stitch their grids.
            at_node=false;
            Fields fine{},coarse{};
            if(!response_at_grid(g.fine,q,lt,fine,at_node)||
               !response_at_grid(g.coarse,q,lt,coarse,at_node))return false;
            blend_result(xvalue,fine,coarse,weight);
            return true;
        },zvalue,at_node);
    },out,at_node);
    return ok?ResultMiss::none:in_grid?ResultMiss::unavailable:ResultMiss::outside;
}
}
namespace {
// Q/T response surfaces are linear in Q and cubic in log T. Differentiate
// these exact interpolation polynomials, including composition and grid blend.
using ResponseGradient=ThermoResultGradient;
constexpr std::array<double Gas::*,7> newton_gas_fields={&Gas::p,&Gas::u,&Gas::ne,&Gas::ad,&Gas::cp,&Gas::dPdrho,&Gas::dPdT};
template<bool NewtonOnly> constexpr const auto& derivative_fields(){if constexpr(NewtonOnly)return newton_gas_fields;else return gas_fields;}
template<bool NewtonOnly> void blend_gradient(ResponseGradient& out,const ResponseGradient& a,const ResponseGradient& b,double w,const std::array<double,4>& dw){
    for(auto field:derivative_fields<NewtonOnly>()){
        const double av=a.value.*field,bv=b.value.*field;
        out.value.*field=lerp(av,bv,w);
        for(size_t k=0;k<4;++k)out.partial[k].*field=lerp(a.partial[k].*field,b.partial[k].*field,w)+(bv-av)*dw[k];
    }
}
template<bool NewtonOnly> bool response_gradient_grid(const DTGrid& g,double q,double t,ResponseGradient& out){
    constexpr double invln10=0.43429448190325182765;
    const auto& r=g.response;
    if(!r.count||r.nodes.empty()||!contains(g,q,t)||t<g.t[r.first]||t>g.t[r.first+r.count-1])return false;
    const auto qi=g.q_search.cell(g.q,q),ti=std::min(g.t_search.cell(g.t,t),r.first+r.count-2);
    const double dq=g.q[qi+1]-g.q[qi],h=g.t[ti+1]-g.t[ti];
    const double fq=frac(q,g.q[qi],g.q[qi+1]),ft=frac(t,g.t[ti],g.t[ti+1]);
    // Piecewise linear Q has a non-unique derivative at a knot; use FD there.
    if(!(fq>0.&&fq<1.)||!(ft>0.&&ft<1.))return false;
    const auto b=hermite(ft,h);
    ResponseGradient rows[2];
    for(size_t j=0;j<2;++j){
        const auto k=r.index(qi+j,ti);
        const auto& a=r.nodes[k];const auto& c=r.nodes[k+1];
        if(!valid_node(a)||!valid_node(c))return false;
        for(auto f:derivative_fields<NewtonOnly>()){
            rows[j].value.*f=b.v[0]*(a.*f)+b.v[1]*(c.*f)+b.d[0]*(r.slopes[k].*f)+b.d[1]*(r.slopes[k+1].*f);
            rows[j].partial[0].*f=invln10*(b.dv[0]*(a.*f)+b.dv[1]*(c.*f)+b.dd[0]*(r.slopes[k].*f)+b.dd[1]*(r.slopes[k+1].*f));
        }
    }
    blend_gradient<NewtonOnly>(out,rows[0],rows[1],fq,{-2*invln10/dq,invln10/dq,0.,0.});
    return true;
}
template<bool NewtonOnly,class Map,class Eval>
bool response_gradient_composition(const Map& map,double x,size_t axis,Eval eval,ResponseGradient& out){
    const auto ends=brackets(map,x);
    if(ends.count==0)return false;
    if(ends.count==1){
        // At composition knots (including the two edges) retain the old FD convention.
        if(x==ends.values[0]->first&&map.size()>1)return false;
        return eval(ends.values[0]->second,out);
    }
    auto lo=ends.values[0],hi=ends.values[1];ResponseGradient a{},b{};
    if(!eval(lo->second,a)||!eval(hi->second,b))return false;
    std::array<double,4> dw{};dw[axis]=1./(hi->first-lo->first);
    blend_gradient<NewtonOnly>(out,a,b,frac(x,lo->first,hi->first),dw);return true;
}
}
template<bool NewtonOnly> bool lookup_gradient_impl(double rho,double t,double x,double z,ThermoResultGradient& out){
    const auto* tab=active_data();
    if(!tab||!tab->memory.valid||!table_detail::thermo_response_enabled()||!(rho>0.&&t>0.))return false;
    const double lt=std::log10(t),q=std::log10(rho)-2*lt+12;
    if(!prepared_free(*tab,lt,z)||!table_detail::thermo_result_composition_only(rho,t,lt,x,z))return false;
    return response_gradient_composition<NewtonOnly>(tab->free_eos,z,3,[&](const auto& row,ResponseGradient& zg){
        return response_gradient_composition<NewtonOnly>(row,x,2,[&](const FreeGrid& g,ResponseGradient& xg){
            const double h=g.fine.t.back()-g.coarse.t.front(),s=frac(lt,g.coarse.t.front(),g.fine.t.back());
            const double w=eos_smooth(s);
            if(w<=0.)return response_gradient_grid<NewtonOnly>(g.fine,q,lt,xg);
            if(w>=1.)return response_gradient_grid<NewtonOnly>(g.coarse,q,lt,xg);
            ResponseGradient a{},b{};
            if(!response_gradient_grid<NewtonOnly>(g.fine,q,lt,a)||!response_gradient_grid<NewtonOnly>(g.coarse,q,lt,b))return false;
            const double dw=30*s*s*(1-s)*(1-s)/(h*2.302585092994046);
            blend_gradient<NewtonOnly>(xg,a,b,w,{dw,0.,0.,0.});return true;
        },zg);
    },out);
}
bool lookup_thermo_result_gradient(double rho,double t,double x,double z,ThermoResultGradient& out){return lookup_gradient_impl<false>(rho,t,x,z,out);}
bool lookup_newton_thermo_gradient(double rho,double t,double x,double z,ThermoResultGradient& out){return lookup_gradient_impl<true>(rho,t,x,z,out);}
ResultMiss lookup_thermo_result(double rho,double t,double x,double z,Gas& out,bool& at_node){
    return lookup_result(rho,t,x,z,out,at_node);
}
namespace table_detail {
bool lookup_entropy_result(double rho,double t,double x,double z,EntropyFields& out){
    const auto* tab=active_data();
    if(!tab||!tab->memory.entropy_valid)return false;
    bool at_node=false;
    return lookup_result(rho,t,x,z,out,at_node)==ResultMiss::none;
}
}

std::string table_memory_diagnostics(){
    const auto* tab=active_data();
    if(!tab)return {};
    const auto& m=tab->memory;
    std::ostringstream out;
    out<<"eos_base_bytes="<<m.eos_raw<<"\neos_interp_bytes="<<m.eos_interp
       <<"\neos_thermo_result_bytes="<<m.response<<"\neos_thermo_interp_bytes="<<m.response_interp
       <<"\nkap_base_bytes="<<m.kap_raw<<"\nkap_interp_bytes="<<m.kap_interp
       <<"\nphysics_tables_bytes="<<m.total<<"\ninit_seconds="<<m.seconds
       <<"\neos_slope_cells_covered="<<m.eos_covered<<"\neos_slope_cells_eligible="<<m.eos_eligible
       <<"\neos_exact_shared_bytes="<<m.exact_thermo
       <<"\nprecompute_seconds="<<m.precompute_seconds<<'\n';
    for(const char* name:{"Cp","Cv","grad_ad","Gamma1","Gamma3_minus_1","chi_T","chi_rho","delta"})
        out<<"thermo_nodes_"<<name<<'='<<m.valid<<'\n';
    for(const char* name:{"P","u","ne","dP_dT","dP_drho","dU_dT","dU_drho","maxwell_defect"})
        out<<"thermo_nodes_"<<name<<'='<<m.valid<<'\n';
    out<<"thermo_nodes_s="<<m.entropy_valid<<'\n';
    out<<"thermo_nodes_dS_dT="<<m.entropy_valid<<"\nthermo_nodes_dS_drho="<<m.entropy_valid<<'\n';
    return out.str();
}

double table_rate(int j,double t){
    const auto* tab=active_data();
    if(!tab)
        throw std::runtime_error("Explodev .s4 pack required");

    const auto& terms=tab->rates.at(j);

    // Exact cache: no temperature rounding or interpolation.
    // Each thread retains four recent temperature states.
    struct Entry {
        const Tables* owner=nullptr;
        unsigned long long gen=0;
        double t=0.,z=0.,lt=0.;
        std::array<double,49> value{};
        std::array<bool,49> valid{};
    };

    static thread_local std::array<Entry,4> cache{};
    static thread_local unsigned cursor=0;

    const auto gen=table_generation();
    Entry* entry=nullptr;

    for(auto& e:cache){
        if(e.owner==tab && e.gen==gen && e.t==t){
            entry=&e;
            break;
        }
    }

    if(!entry){
        entry=&cache[cursor++ % cache.size()];
        entry->owner=tab;
        entry->gen=gen;
        entry->t=t;
        entry->z=std::cbrt(t);
        entry->lt=std::log(t);
        entry->valid.fill(false);
    }

    if(entry->valid[j])
        return entry->value[j];

    const double z=entry->z;
    double sum=0.;

    for(const auto& a:terms){
        sum+=std::exp(
            a[0]+a[1]/t+a[2]/z+a[3]*z+
            a[4]*t+a[5]*t*z*z+a[6]*entry->lt);
    }

    if(!std::isfinite(sum))
        throw std::runtime_error("REACLIB fit overflow");

    entry->value[j]=sum;
    entry->valid[j]=true;

    return sum;
}

TableRateDerivatives table_rate_derivatives(int j,double t){
    const auto* tab=active_data();

    if(!tab)
        throw std::runtime_error("Explodev .s4 pack required");

    if(!(t>0.) || !std::isfinite(t))
        throw std::domain_error("Invalid REACLIB temperature");

    const double z=std::cbrt(t);
    const double lt=std::log(t);

    TableRateDerivatives result{};

    for(const auto& a:tab->rates.at(j)){
        const double r=std::exp(
            a[0]+a[1]/t+a[2]/z+a[3]*z+
            a[4]*t+a[5]*t*z*z+a[6]*lt);

        result.value+=r;

        if(r==0.)continue;

        const double slope=
            -a[1]/t
            -a[2]/(3*z)
            +a[3]*z/3
            +a[4]*t
            +(5./3.)*a[5]*t*z*z
            +a[6];

        result.d_rate_dlnT9+=r*slope;
    }

    if(!std::isfinite(result.value) ||
       !std::isfinite(result.d_rate_dlnT9))
        throw std::runtime_error(
            "Nonfinite REACLIB derivative");

    return result;
}
unsigned long long opacity_generation(){return opacity_revision.load(std::memory_order_acquire);}
void set_opacity_family(int family){
    if(family<0||family>1)throw std::invalid_argument("opacity family must be 0 (MB22) or 1 (A09)");
    const auto* tab=active_data();
    if(family==1&&tab&&(tab->hot[1].empty()||tab->cool[1].empty()))
        throw std::runtime_error("A09 opacity tables are unavailable in this .s4; select MB22 or generate a Full pack");
    if(selected_opacity_family.exchange(family,std::memory_order_acq_rel)!=family)
        opacity_revision.fetch_add(1,std::memory_order_release);
}
double table_opacity(double rho,double t,double x,double z){
    const auto* tab=active_data();
    if(!tab)throw std::runtime_error("Explodev .s4 pack required");
    const int family=selected_opacity_family.load(std::memory_order_acquire);
    if(family==1&&(tab->hot[1].empty()||tab->cool[1].empty()))
        throw std::runtime_error("A09 opacity tables are unavailable in this .s4; select MB22 or generate a Full pack");
    double lt=std::log10(t),lr=std::log10(rho)-3*lt+18;
    auto eval=[&](const Family& f){return composition(f,z,[&](const ByX& row){
        return composition(row,x,[&](const Kap& k){return grid(k,lr,lt);});
    });};
    double w=smooth((lt-3.9)/.2);
    double lgLow=0,lgHigh=0;
    if(w<1)lgLow=eval(tab->cool[family]);
    if(w>0)lgHigh=eval(tab->hot[family]);
    return std::pow(10.,lerp(lgLow,lgHigh,w));
}
namespace {
using KapDual=xad::Dual<4>;
template<class Map,class Eval> KapDual opacity_composition_gradient(const Map& map,KapDual x,Eval eval){
    if(map.empty())throw std::domain_error("Empty opacity composition table");
    if(map.size()==1||x.v<map.begin()->first)return eval(map.begin()->second);
    if(x.v>map.rbegin()->first)return eval(map.rbegin()->second);
    auto hi=map.upper_bound(x.v);
    if(hi==map.end())hi=std::prev(map.end());
    const auto lo=std::prev(hi);
    using It=typename Map::const_iterator;
    std::array<std::pair<It,KapDual>,4> cache{};size_t used=0;
    auto val=[&](It it){for(size_t k=0;k<used;++k)if(cache[k].first==it)return cache[k].second;
        auto a=eval(it->second);cache[used++]={it,a};return a;};
    auto sec=[&](It a,It b){return (val(b)-val(a))/(b->first-a->first);};
    auto slope=[&](It at){auto next=std::next(at);if(at==map.begin())return sec(at,next);
        if(next==map.end())return sec(std::prev(at),at);
        auto prev=std::prev(at);auto l=sec(prev,at),r=sec(at,next);
        if(l.v*r.v<=0.)return KapDual(0.);
        double hl=at->first-prev->first,hr=next->first-at->first,w1=2*hr+hl,w2=hr+2*hl;
        return (w1+w2)/(w1/l+w2/r);};
    double h=hi->first-lo->first;auto w=(x-lo->first)/h;
    return (1+2*w)*(1-w)*(1-w)*val(lo)+w*w*(3-2*w)*val(hi)+h*w*(1-w)*(1-w)*slope(lo)+h*w*w*(w-1)*slope(hi);
}
KapDual opacity_grid_gradient(const Kap& k,double r,double t){
    const Jet rj(r,1,0),tj(t,0,1);
    const size_t nt=k.t.size(),ri=k.r_search.cell(k.r,r),ti=k.t_search.cell(k.t,t);
    const double width=k.t[ti+1]-k.t[ti];
    const auto local=interp::clamp01((tj-k.t[ti])/width);
    const auto v=interp::pchip_at(k.r,rj,ri,[&](size_t i){return jet_row(k.t,tj,ti,local,width,k.slopes,i,[&](size_t j){return k.value[i*nt+j];});});
    constexpr double invln10=0.43429448190325182765;
    KapDual out(v.v);out.d[0]=(v.t-3*v.q)*invln10;out.d[1]=v.q*invln10;return out;
}
}
OpacityGradient table_opacity_gradient(double rho,double t,double x,double z){
    const auto* tab=active_data();if(!tab)throw std::runtime_error("Explodev .s4 pack required");
    const int family=selected_opacity_family.load(std::memory_order_acquire);
    const double lt=std::log10(t),lr=std::log10(rho)-3*lt+18;
    const auto xd=KapDual::variable(x,2),zd=KapDual::variable(z,3);
    auto eval=[&](const Family& f){return opacity_composition_gradient(f,zd,[&](const ByX& row){
        return opacity_composition_gradient(row,xd,[&](const Kap& k){return opacity_grid_gradient(k,lr,lt);});});};
    const double a=std::clamp((lt-3.9)/.2,0.,1.);KapDual w(smooth(a));
    if(a>0.&&a<1.)w.d[0]=6*a*(1-a)/(.2*2.302585092994046);
    KapDual lo,hi;if(w.v<1.)lo=eval(tab->cool[family]);if(w.v>0.)hi=eval(tab->hot[family]);
    auto lg=lo+(hi-lo)*w;
    OpacityGradient out;out.value=std::pow(10.,lg.v);
    for(size_t j=0;j<4;++j)out.partial[j]=out.value*2.302585092994046*lg.d[j];
    return out;
}

}
