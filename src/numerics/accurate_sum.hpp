#pragma once
#include "beta1_precision.hpp"
#include "x_dual.hpp"
#include <array>
namespace star::numerics {
// Recovered Round5 portable compensated accumulation adapter, not native quad AD.
template<class T> beta1::DD split_dd(T x){const double hi=static_cast<double>(x);return beta1::DD(hi,static_cast<double>(x-static_cast<T>(hi)));}
template<class... V> long double accurate_sum(V... v){beta1::DD s;((s+=split_dd(v)),...);return static_cast<long double>(s.hi)+static_cast<long double>(s.lo);}
template<std::size_t N,class T> struct AccurateADSum {
    beta1::DD value;std::array<beta1::DD,N> derivative{};
    void add(const xad::Dual<N,T>& a){value+=split_dd(a.v);for(std::size_t j=0;j<N;++j)derivative[j]+=split_dd(a.d[j]);}
    xad::Dual<N,T> result()const{auto cv=[](beta1::DD x){return static_cast<T>(x.hi)+static_cast<T>(x.lo);};xad::Dual<N,T> r(cv(value));for(std::size_t j=0;j<N;++j)r.d[j]=cv(derivative[j]);return r;}
};
template<std::size_t N,class T,class... Args> xad::Dual<N,T> accurate_ad_sum(const xad::Dual<N,T>& a,const Args&... others){AccurateADSum<N,T> s;s.add(a);(s.add(others),...);return s.result();}

// A wide first-order accumulator retains the low word of the value AND each
// derivative through cancellation, then converts before equation scaling.
// This is an implementation of the source's accurate-sum contract, not
// binary128 bit-for-bit arithmetic or a port of its entire generated module.
template<size_t N,class T> struct AccurateAD {
    beta1::DD v; std::array<beta1::DD,N> d{};
    AccurateAD()=default;
    explicit AccurateAD(const xad::Dual<N,T>& a):v(split_dd(a.v)){for(size_t j=0;j<N;++j)d[j]=split_dd(a.d[j]);}
    AccurateAD& operator+=(const AccurateAD& a){v+=a.v;for(size_t j=0;j<N;++j)d[j]+=a.d[j];return *this;}
    AccurateAD& operator-=(const AccurateAD& a){v-=a.v;for(size_t j=0;j<N;++j)d[j]-=a.d[j];return *this;}
    friend AccurateAD operator+(AccurateAD a,const AccurateAD& b){return a+=b;}
    friend AccurateAD operator-(AccurateAD a,const AccurateAD& b){return a-=b;}
    friend AccurateAD operator*(const AccurateAD& a,const AccurateAD& b){AccurateAD r;r.v=a.v*b.v;for(size_t j=0;j<N;++j)r.d[j]=a.d[j]*b.v+a.v*b.d[j];return r;}
    friend AccurateAD operator/(const AccurateAD& a,const AccurateAD& b){AccurateAD r;r.v=a.v/b.v;for(size_t j=0;j<N;++j)r.d[j]=(a.d[j]-r.v*b.d[j])/b.v;return r;}
    xad::Dual<N,T> result()const{auto cv=[](beta1::DD x){return static_cast<T>(x.hi)+static_cast<T>(x.lo);};xad::Dual<N,T> r(cv(v));for(size_t j=0;j<N;++j)r.d[j]=cv(d[j]);return r;}
};
template<size_t N,class T,class... Args>
xad::Dual<N,T> accurate_scaled_sum(const xad::Dual<N,T>& scale,const xad::Dual<N,T>& first,const Args&... terms){
    AccurateAD<N,T> r(first);( (r+=AccurateAD<N,T>(terms)), ... );
    return r.result()*scale; // native converts before applying equation scale
}
template<class... V> double accurate_scaled_scalar(double scale,V... v){
    beta1::DD r;((r+=split_dd(v)),...);return r.value()*scale; // native rounds before scaling
}
}
