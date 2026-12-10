#pragma once

#include <algorithm>
#include <cmath>
#include <vector>
#include <utility>

namespace star::rc0 {

// Powell dogleg for min ||F + J p||^2 / 2. The caller supplies D in the units
// of its unknowns. The trust region is ||D p|| <= radius.
class Dogleg {
    std::vector<double> scale, gradient, cauchy, full, image;
    double full_norm=0., cauchy_norm=0.;
    static double dot(const std::vector<double>& a,const std::vector<double>& b) {
        long double sum=0.;
        for(size_t i=0;i<a.size();++i)sum+=static_cast<long double>(a[i])*b[i];
        return double(sum);
    }
public:
    template<class Groups,class Grid>
    Dogleg(const Groups& jac,const Grid& f,const std::vector<double>& newton,std::vector<double> units)
        :scale(std::move(units)),gradient(newton.size()),cauchy(newton.size()),
         full(newton.size()),image(newton.size()) {
        const size_t width=f.front().size();
        for(const auto& group:jac)for(const auto& e:group) {
            gradient[e.col]+=e.v*f[e.row/width][e.row%width];
        }
        for(size_t i=0;i<scale.size();++i) {
            scale[i]=scale[i]>0.?scale[i]:1.;
            gradient[i]/=scale[i];
            full[i]=scale[i]*newton[i];
        }
        full_norm=std::sqrt(dot(full,full));
        for(const auto& group:jac)for(const auto& e:group)
            image[e.row]+=e.v*(-gradient[e.col]/scale[e.col]);
        const double squared=dot(image,image), g2=dot(gradient,gradient);
        if(!(squared>0.)||!std::isfinite(squared)||!(g2>0.)||!std::isfinite(g2))return;
        for(size_t i=0;i<scale.size();++i)cauchy[i]=-gradient[i]*(g2/squared);
        cauchy_norm=std::sqrt(dot(cauchy,cauchy));
    }

    std::vector<double> step(double radius,bool& boundary) const {
        boundary=false;
        if(!(radius>0.)||!std::isfinite(full_norm)||!(cauchy_norm>0.)||
           !std::isfinite(cauchy_norm))return {};
        std::vector<double> p(full.size());
        if(full_norm<=radius)p=full;
        else if(cauchy_norm>=radius) {
            boundary=true;
            for(size_t i=0;i<p.size();++i)p[i]=radius/cauchy_norm*cauchy[i];
        } else {
            boundary=true;
            for(size_t i=0;i<p.size();++i)p[i]=full[i]-cauchy[i];
            const double a=dot(p,p), b=dot(cauchy,p);
            const double gap=(radius-cauchy_norm)*(radius+cauchy_norm);
            const double root=std::sqrt(std::fma(a,gap,b*b));
            if(!(a>0.)||!std::isfinite(root))return {};
            const double fraction=std::clamp(b>=0.?gap/(root+b):(root-b)/a,0.,1.);
            for(size_t i=0;i<p.size();++i)p[i]=std::fma(fraction,p[i],cauchy[i]);
        }
        for(size_t i=0;i<p.size();++i)p[i]/=scale[i];
        return p;
    }

    template<class Groups,class Grid>
    double predicted(const Groups& jac,const Grid& f,const std::vector<double>& p) {
        std::fill(image.begin(),image.end(),0.);
        for(const auto& group:jac)for(const auto& e:group)image[e.row]+=e.v*p[e.col];
        long double sum=0.;
        const size_t width=f.front().size();
        for(size_t i=0;i<image.size();++i)
            sum-=static_cast<long double>(image[i])*(f[i/width][i%width]+.5*image[i]);
        return double(sum);
    }

    template<class Grid>
    static double actual(const Grid& before,const Grid& after) {
        long double sum=0.;
        for(size_t i=0;i<before.size();++i)for(size_t j=0;j<before[i].size();++j)
            sum+=.5L*(static_cast<long double>(before[i][j])-after[i][j])*
                (static_cast<long double>(before[i][j])+after[i][j]);
        return double(sum);
    }
};
}
