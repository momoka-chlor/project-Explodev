#pragma once
#include <cmath>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <vector>
#include <stdexcept>
namespace star::interp {
// Small exact-value caches use this only for slot selection and always
// compare their full keys. Fold all exponent and mantissa bits into the index.
inline std::uint64_t coordinate_key(double value) noexcept {
    std::uint64_t bits=0;
    static_assert(sizeof(bits)==sizeof(value));
    if(value!=0.)std::memcpy(&bits,&value,sizeof(bits));
    bits^=bits>>31;
    bits*=UINT64_C(0x9e3779b185ebca87);
    return bits^(bits>>32);
}
// First-order automatic differentiation of the actual interpolation polynomial.
// Coordinates are supplied by the caller; derivatives follow the selected limiter branch.
struct Jet {
    double v=0, q=0, t=0;
    constexpr Jet(double value=0,double dq=0,double dt=0):v(value),q(dq),t(dt){}
};
inline Jet operator+(Jet a,Jet b){return {a.v+b.v,a.q+b.q,a.t+b.t};}
inline Jet operator-(Jet a,Jet b){return {a.v-b.v,a.q-b.q,a.t-b.t};}
inline Jet operator*(Jet a,Jet b){return {a.v*b.v,a.q*b.v+a.v*b.q,a.t*b.v+a.v*b.t};}
inline Jet operator/(Jet a,Jet b){const double v=a.v/b.v;return {v,(a.q-v*b.q)/b.v,(a.t-v*b.t)/b.v};}
// Constant-axis arithmetic needs no derivative products with zero.
inline Jet operator+(double a,Jet b){return {a+b.v,b.q,b.t};}
inline Jet operator-(double a,Jet b){return {a-b.v,-b.q,-b.t};}
inline Jet operator-(Jet a,double b){return {a.v-b,a.q,a.t};}
inline Jet operator*(double a,Jet b){return {a*b.v,a*b.q,a*b.t};}
inline Jet operator*(Jet a,double b){return {a.v*b,a.q*b,a.t*b};}
inline Jet operator/(Jet a,double b){return {a.v/b,a.q/b,a.t/b};}
inline Jet operator/(double a,Jet b){
    const double v=a/b.v;
    return {v,(0.-v*b.q)/b.v,(0.-v*b.t)/b.v};
}
inline Jet exp10(Jet a){const double v=std::pow(10.,a.v),d=2.302585092994046*v;return {v,d*a.q,d*a.t};}
inline Jet smooth5(Jet a){if(a.v<=0)return 0;if(a.v>=1)return 1;return a*a*a*(10+a*(-15+6*a));}
inline Jet clamp01(Jet a){if(a.v<0)return 0;if(a.v>1)return 1;return a;}
// Same weighted harmonic slope as Stage8 PCHIP; Steffen is separately available.
inline Jet slope(Jet l,Jet r,double hl,double hr,bool steffen=false){
    if(l.v==0||r.v==0||std::signbit(l.v)!=std::signbit(r.v))return 0;
    if(steffen){Jet p=(hr*l+hl*r)/(hl+hr);Jet a=2*l,b=2*r;
        return std::abs(a.v)<=std::abs(b.v)&&std::abs(a.v)<=std::abs(p.v)?a:std::abs(b.v)<=std::abs(p.v)?b:p;}
    const double w1=2*hr+hl,w2=hr+2*hl;
    return (w1+w2)/(w1/l+w2/r);
}
struct CubicWeights {
    Jet left,right,left_slope,right_slope;
    CubicWeights(Jet s,double h):left((1+2*s)*(1-s)*(1-s)),
        right(s*s*(3-2*s)),left_slope(h*s*(1-s)*(1-s)),right_slope(h*s*s*(s-1)){}
    Jet evaluate(Jet a,Jet b,Jet da,Jet db)const{
        return left*a+right*b+left_slope*da+right_slope*db;
    }
    Jet evaluate_nodes(double a,double b,double da,double db)const{
        return left*a+right*b+left_slope*da+right_slope*db;
    }
    Jet at_fixed_coordinate(Jet a,Jet b,Jet da,Jet db)const{
        return left.v*a+right.v*b+left_slope.v*da+right_slope.v*db;
    }
};
inline Jet cubic(Jet a,Jet b,Jet da,Jet db,Jet s,double h){
    return CubicWeights(s,h).evaluate(a,b,da,db);
}
struct PchipCell {
    double h,left,right;
    CubicWeights weights;
    PchipCell(const std::vector<double>& axis,Jet x,size_t i):h(axis[i+1]-axis[i]),
        left(i?axis[i]-axis[i-1]:0.),right(i+2<axis.size()?axis[i+2]-axis[i+1]:0.),
        weights(clamp01((x-axis[i])/h),h){}
    template<class F> Jet evaluate(size_t i,F f,bool steffen=false)const{
        const Jet a=f(i),b=f(i+1),sec=(b-a)/h;
        const Jet da=left>0.?slope((a-f(i-1))/left,sec,left,h,steffen):sec;
        const Jet db=right>0.?slope(sec,(f(i+2)-b)/right,h,right,steffen):sec;
        return weights.evaluate(a,b,da,db);
    }
};
template<class F> Jet pchip_at(const std::vector<double>& axis,Jet x,size_t i,F f,bool steffen=false){
    return PchipCell(axis,x,i).evaluate(i,f,steffen);
}
template<class F> Jet pchip(const std::vector<double>& axis,Jet x,F f,bool steffen=false){
    if(axis.size()<2)throw std::domain_error("interpolation axis too short");
    const size_t i=static_cast<size_t>(std::clamp<std::ptrdiff_t>(
        std::upper_bound(axis.begin(),axis.end(),x.v)-axis.begin()-1,0,axis.size()-2));
    return pchip_at(axis,x,i,f,steffen);
}
// Clamped cubic spline second derivatives. This is the standard tridiagonal
// solution for specified endpoint first derivatives; condint uses flag 3,
// i.e. zero slope at both ends, on every rho/T line.
inline void clamped_spline_second(const std::vector<double>& x,
                           const std::vector<double>& y,
                           std::vector<double>& y2) {
    const size_t n=x.size();
    if (n<2 || y.size()!=n) throw std::runtime_error("Invalid cubic-spline line");
    for(size_t i=0;i<n;i++)if(!std::isfinite(x[i])||!std::isfinite(y[i])||(i&&x[i]<=x[i-1]))throw std::domain_error("invalid spline nodes");
    std::vector<double> u(n-1,0.0);
    y2.assign(n,0.0);
    const double h0=x[1]-x[0];
    y2[0]=-0.5;
    u[0]=(3.0/h0)*((y[1]-y[0])/h0); // left endpoint slope = 0
    for (size_t i=1;i+1<n;++i) {
        const double h_left=x[i]-x[i-1];
        const double h_right=x[i+1]-x[i];
        const double sig=h_left/(h_left+h_right);
        const double p=sig*y2[i-1]+2.0;
        y2[i]=(sig-1.0)/p;
        const double d_left=(y[i]-y[i-1])/h_left;
        const double d_right=(y[i+1]-y[i])/h_right;
        u[i]=(6.0*(d_right-d_left)/(h_left+h_right)-sig*u[i-1])/p;
    }
    const double hn=x[n-1]-x[n-2];
    const double qn=0.5;
    const double un=(3.0/hn)*(0.0-(y[n-1]-y[n-2])/hn); // right slope = 0
    y2[n-1]=(un-qn*u[n-2])/(qn*y2[n-2]+1.0);
    for (size_t k=n-1;k-->0;) y2[k]=y2[k]*y2[k+1]+u[k];
}

}
