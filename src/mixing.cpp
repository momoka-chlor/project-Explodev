#include "physics.hpp"
namespace star {
void diffuse(std::vector<Mix>& y,const std::vector<double>& dm,const std::vector<double>& k,double dt){
    // Eliminate fluxes with positive mass pivots; avoids cancellation for large D*dt.
    int n=y.size();std::vector<double> upper(n);
    double carried=0;Mix source{};
    for(int i=0;i<n;i++){
        double mass=dm[i]+carried,face=i+1<n?dt*k[i]:0,diag=mass+face;
        upper[i]=face/diag;
        for(int j=0;j<NISO;j++){
            double rhs=dm[i]*y[i][j]+source[j];source[j]=upper[i]*rhs;
            y[i][j]=rhs/diag;
        }
        carried=upper[i]*mass;
    }
    for(int i=n-2;i>=0;i--)for(int j=0;j<NISO;j++)y[i][j]+=upper[i]*y[i+1][j];
}
}
