#include "tables.hpp"
#include "conduction.hpp"
#include "physics.hpp"
#include <algorithm>
#include <cmath>
namespace star {
double opacity(double rho,double t,double ne,const Mix& y){
    double metals=0;for(int i=3;i<NISO;i++)metals+=A[i]*y[i];
    double k=table_opacity(rho,t,y[0],metals);
    double cond=conductive_opacity(rho,t,y);
    return 1/(1/k+1/cond);
}
}
