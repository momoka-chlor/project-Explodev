#pragma once
#include <array>
#include <vector>
#include <string>
namespace star {
constexpr double pi=3.141592653589793,G=6.67430e-8,Ms=1.98847e33,Rs=6.957e10,Ls=3.828e33;
constexpr double kb=1.380649e-16,mu=1.6605390666e-24,me=9.1093837e-28,h=6.62607015e-27;
constexpr double rad=7.5657e-15,c=2.99792458e10,ev=1.602176634e-12,year=31557600;
// Nine active isotopes plus an inert heavy-element reservoir, represented by Fe56 for EOS.
constexpr int NISO=10;
using Mix=std::array<double,NISO>;
constexpr std::array<int,NISO> A={1,3,4,12,14,16,20,24,28,56};
constexpr std::array<int,NISO> ZNUC={1,2,2,6,7,8,10,12,14,26};
struct Gas {double p,u,ne,ad,cv,cp,dPdrho,dPdT; double maxwell_defect=0.;
    double gamma1=0.,gamma3_minus_one=0.,chi_t=0.,chi_rho=0.,delta=0.,dUdrho=0.;};
// Scratch lifetime is one Jacobian stencil. Only EOS leaves proven to
// depend on composition through X and Z may publish an entry.
struct EosStencil {
    struct Entry {double rho=0.,temperature=0.,hydrogen=0.,metals=0.;Gas response{};};
    std::array<Entry,8> entries{};
    unsigned next=0;
};
Gas eos_stencil(double rho,double t,const Mix& y,EosStencil& scratch);
Gas eos(double rho,double t,const Mix& y);
unsigned long long eos_derivative_fallbacks();
std::string eos_diagnostics();
void reset_eos_diagnostics();
// Entropy derivative order: temperature at fixed density, then density at fixed temperature.
std::array<double,2> specific_entropy_partials(double rho,double t,const Mix& y);
double specific_entropy(double rho,double t,const Mix& y);
double density_at_PT(double p,double t,const Mix& y);
double opacity(double rho,double t,double ne,const Mix& y);
constexpr int NPOWER=11;
struct Burn {Mix y; double pp,cn,he=0,heavy=0; std::array<double,NPOWER> channels{};};
struct NetworkRates { Mix dydt{}; Burn power{}; };
struct NetworkJacobian {
    // Thermal partials: ln T, ln rho, and electron fraction Ye (independent).
    std::array<Mix,3> thermal_rates{};
    std::array<double,3> thermal_power{};
    std::array<Mix,NISO> abundance_rates{}; // derivative w.r.t. mass fractions, not Y
    Mix abundance_power{};
};
NetworkJacobian network_jacobian(double rho,double t,double ye,const Mix& y);
NetworkRates network_rates(double rho,double t,double ye,const Mix& y,const Mix& reference);
// All five thermal loss channels, erg g^-1 s^-1. Weak nuclear losses
// remain in the reaction Q values and must not be subtracted a second time.
struct NeutrinoLosses {
    double pair=0.,plasma=0.,photo=0.,brem=0.,recombination=0.;
    double total() const {return pair+plasma+photo+brem+recombination;}
};
NeutrinoLosses neutrino_components(double rho,double t,const Mix& y);
bool neutrino_gradient(double rho,double t,const Mix& y,std::array<double,2+NISO>& out);
double neutrino_loss(double rho,double t,double ye,const Mix& y);
Burn burn(double rho,double t,double ye,const Mix& y,double dt);
Mix initial(double Z=.018,double initial_helium=-1);
void diffuse(std::vector<Mix>& y,const std::vector<double>& dm,const std::vector<double>& conduct,double dt);
}
