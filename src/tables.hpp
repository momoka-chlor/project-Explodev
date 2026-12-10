#pragma once
#include "table_performance.hpp"
#include <string>
#include <array>
#include <memory>
#include <functional>
#include <cstddef>
#include "physics.hpp"
namespace star {
// Optional platform resource check before allocating table arrays.
using TableMemoryCheck=std::function<void(std::size_t)>;
void load_tables(const std::string& filename,TableMemoryCheck check={},const TableOptions& options={});
void unload_tables();
// An immutable loaded pack, shared without copying its physical tables.
struct Tables;
using TableHandle=std::shared_ptr<const Tables>;
TableHandle share_tables();
void attach_tables(const TableHandle& handle);
struct TableTherm {double p,u,ne;};
struct ThermDerivatives {TableTherm value; double dpdrho,dpdt,dudrho,dudt;};
ThermDerivatives dt_therm_derivatives(double rho,double t,double x,double z);
ThermDerivatives free_eos_therm_derivatives(double rho,double t,double x,double z);

struct TablePotential {
    double f,fq,ft,fqq,fqt,ftt,electron_fraction;
};
struct HelmPotential {
    double f,fd,ft,fdd,fdt,ftt;
};
struct BlendDerivatives {
    double value,dq,dt,dqq,dqt,dtt;
};
BlendDerivatives independent_free_weight(double rho,double t,double x,double z);
TableTherm dt_therm(double rho,double t,double x,double z);
bool thermodynamically_consistent_tables();
TablePotential dt_potential(double rho,double t,double x,double z);
bool tables_active();
bool lookup_exact_thermo(double rho,double t,const Mix& y,Gas& out);
void store_exact_thermo(double rho,double t,const Mix& y,const Gas& out);
unsigned long long table_generation();
bool has_free_eos();
bool opal_available(double rho,double t,double x,double z);
double free_eos_weight(double rho,double t,double x,double z);
BlendDerivatives free_eos_weight_derivatives(double rho,double t,double x,double z);
BlendDerivatives transition(double value,double lo,double hi,double dq=0.,double dt=1.);
struct EntropyResponse {double s,dSdT,dSdrho;};
EntropyResponse table_entropy_response(bool free,double rho,double t,double x,double z);
std::string table_memory_diagnostics();
double table_entropy(bool free,double rho,double t,double x,double z);
TablePotential free_eos_potential(double rho,double t,double x,double z);
TableTherm free_eos_therm(double rho,double t,double x,double z);
bool full_network_tables();
double table_rate(int channel,double t9);

struct TableRateDerivatives {
    double value;
    double d_rate_dlnT9;
};

TableRateDerivatives table_rate_derivatives(
    int channel,double t9);
struct Electrons {double pressure,energy;}; // energy per gram for Ye=1
Electrons helm_electrons(double densityYe,double t);
HelmPotential helm_potential(double densityYe,double t);
bool helm_potential_third(double densityYe,double t,HelmPotential& value,std::array<double,4>& third);
unsigned long long opacity_generation();
void set_opacity_family(int family); // 0=MB22, 1=A09 (AGSS09)
double table_opacity(double rho,double t,double x,double z);
struct OpacityGradient { double value=0.; std::array<double,4> partial{}; }; // lnT,lnrho,X,Z
OpacityGradient table_opacity_gradient(double rho,double t,double x,double z);
}
