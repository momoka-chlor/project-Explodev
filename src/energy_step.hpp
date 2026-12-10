#pragma once
namespace star::energy_step {
// Exact integral of P dV with linear-in-time face pressure and radius.
inline long double pressure_work_from_displacement(long double r0,long double dr,long double p0,long double p1,long double dt){
 constexpr long double pi=3.1415926535897932384626433832795L;
 const long double dp=p1-p0;
 return 4*pi*dr/dt*(p0*(r0*r0+r0*dr+dr*dr/3)+dp*(r0*r0/2+2*r0*dr/3+dr*dr/4));
}
inline long double pressure_work(long double r0,long double r1,long double p0,long double p1,long double dt){
 return pressure_work_from_displacement(r0,r1-r0,p0,p1,dt);
}
inline long double specific_volume_change(long double rho0,long double rho1){return (rho0-rho1)/(rho0*rho1);}
}
