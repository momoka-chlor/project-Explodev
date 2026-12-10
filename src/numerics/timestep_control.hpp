#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
namespace star::numerics {
// timestep.f90 eval_varcontrol, 129577--129642.
// The upstream nz-1 three-point term is evaluated but not accumulated.
template<class Getter>
double eval_varcontrol(int n,Getter get){
    if(n<4)return std::numeric_limits<double>::infinity();
    double sumvar=0.,sumscales=0.;
    for(int j:{0,2,3}){
        auto diff=[&](int i,int k){double a=0.,b=0.;for(int z=i;z<=k;++z){a+=get(false,j,z);b+=get(true,j,z);}return std::abs(a-b)/(k-i+1);};
        double sum=0.;
        for(int k=2;k<n-2;++k)sum+=diff(k-2,k+2);
        sum+=std::abs(2*get(false,j,0)+get(false,j,1)-2*get(true,j,0)-get(true,j,1))/3.;
        sum+=std::abs(2*get(false,j,n-1)+get(false,j,n-2)-2*get(true,j,n-1)-get(true,j,n-2))/3.;
        // center-first mapping: Fortran k=2 is C++ n-2.
        sum+=diff(n-3,n-1);
        if(j==3)sum/=3.;
        sumvar+=sum;
        sumscales+=std::max(1.,std::abs(get(true,j,n-1)));
    }
    return sumvar/sumscales/(3*n);
}
}
