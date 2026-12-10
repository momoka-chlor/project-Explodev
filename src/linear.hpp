#pragma once
#include <array>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
namespace star {
template<int N,int K> void eliminate(double (&m)[N][N],double (&rhs)[N][K]){
    for(int i=0;i<N;i++){
        double scale=0;
        for(int j=0;j<N;j++){
            if(!std::isfinite(m[i][j]))throw std::runtime_error("nonfinite Newton Jacobian");
            scale=std::max(scale,std::abs(m[i][j]));
        }
        if(!(scale>0))throw std::runtime_error("empty Newton Jacobian row");
        for(int j=0;j<N;j++)m[i][j]/=scale;
        for(int j=0;j<K;j++){
            if(!std::isfinite(rhs[i][j]))throw std::runtime_error("nonfinite Newton residual");
            rhs[i][j]/=scale;
        }
    }
    for(int j=0;j<N;j++){
        int p=j;
        for(int k=j+1;k<N;k++)if(std::abs(m[k][j])>std::abs(m[p][j]))p=k;
        if(!std::isfinite(m[p][j])||std::abs(m[p][j])<1e-28)throw std::runtime_error("singular Newton block");
        std::swap_ranges(m[j],m[j]+(p==j?0:N),m[p]);
        std::swap_ranges(rhs[j],rhs[j]+(p==j?0:K),rhs[p]);
        double div=m[j][j];
        for(int k=j;k<N;k++)m[j][k]/=div;
        for(int k=0;k<K;k++)rhs[j][k]/=div;
        for(int i=0;i<N;i++)if(i!=j){
            double f=m[i][j];
            for(int k=j;k<N;k++)m[i][k]-=f*m[j][k];
            for(int k=0;k<K;k++)rhs[i][k]-=f*rhs[j][k];
        }
    }
    for(int i=0;i<N;i++)for(int j=0;j<K;j++)if(!std::isfinite(rhs[i][j]))
        throw std::runtime_error("nonfinite Newton solution");
}
}
