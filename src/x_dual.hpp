#pragma once
// First-order forward mode, no changes to the scalar physical residual.
#include <array>
#include <cmath>
#include <algorithm>
#include <cstddef>
namespace star::xad {
template<std::size_t N, class T=double> struct Dual {
    T v{}; std::array<T,N> d{};
    Dual()=default; Dual(T value):v(value){}
    template<class U> explicit Dual(const Dual<N,U>& b):v(static_cast<T>(b.v)){for(size_t k=0;k<N;++k)d[k]=static_cast<T>(b.d[k]);}
    static Dual variable(T value,size_t k,T scale=1){Dual a(value);a.d[k]=scale;return a;}
    Dual& operator+=(const Dual& b){v+=b.v;for(size_t k=0;k<N;++k)d[k]+=b.d[k];return *this;}
    Dual& operator-=(const Dual& b){v-=b.v;for(size_t k=0;k<N;++k)d[k]-=b.d[k];return *this;}
    Dual& operator*=(const Dual& b){*this=*this*b;return *this;}
    friend Dual operator+(Dual a,const Dual& b){return a+=b;}
    friend Dual operator-(Dual a,const Dual& b){return a-=b;}
    friend Dual operator-(const Dual& a){Dual r(-a.v);for(size_t k=0;k<N;++k)r.d[k]=-a.d[k];return r;}
    friend Dual operator*(const Dual& a,const Dual& b){Dual r(a.v*b.v);for(size_t k=0;k<N;++k)r.d[k]=a.d[k]*b.v+a.v*b.d[k];return r;}
    friend Dual operator/(const Dual& a,const Dual& b){Dual r(a.v/b.v);for(size_t k=0;k<N;++k)r.d[k]=(a.d[k]-r.v*b.d[k])/b.v;return r;}
    friend bool operator<(const Dual& a,const Dual& b){return a.v<b.v;}
    friend bool operator>(const Dual& a,const Dual& b){return a.v>b.v;}
    friend bool operator<=(const Dual& a,const Dual& b){return a.v<=b.v;}
    friend bool operator>=(const Dual& a,const Dual& b){return a.v>=b.v;}
};
inline double value(double a){return a;}
template<size_t N,class T> T value(const Dual<N,T>& a){return a.v;}
template<size_t N,class T> Dual<N,T> log(const Dual<N,T>& a){Dual<N,T> r(std::log(a.v));for(size_t k=0;k<N;++k)r.d[k]=a.d[k]/a.v;return r;}
template<size_t N,class T> Dual<N,T> log1p(const Dual<N,T>& a){Dual<N,T> r(std::log1p(a.v));for(size_t k=0;k<N;++k)r.d[k]=a.d[k]/(1+a.v);return r;}
template<size_t N,class T> Dual<N,T> exp(const Dual<N,T>& a){Dual<N,T> r(std::exp(a.v));for(size_t k=0;k<N;++k)r.d[k]=a.d[k]*r.v;return r;}
template<size_t N,class T> Dual<N,T> expm1(const Dual<N,T>& a){Dual<N,T> r(std::expm1(a.v));const T e=std::exp(a.v);for(size_t k=0;k<N;++k)r.d[k]=a.d[k]*e;return r;}
template<size_t N,class T> Dual<N,T> sqrt(const Dual<N,T>& a){Dual<N,T> r(std::sqrt(a.v));for(size_t k=0;k<N;++k)r.d[k]=a.d[k]/(2*r.v);return r;}
template<size_t N,class T> Dual<N,T> pow(const Dual<N,T>& a,double b){Dual<N,T> r(std::pow(a.v,b));const T slope=b*std::pow(a.v,b-1);for(size_t k=0;k<N;++k)r.d[k]=a.d[k]*slope;return r;}
template<size_t N,class T> Dual<N,T> abs(const Dual<N,T>& a){return a.v<0?-a:a;}
template<size_t N,class T> Dual<N,T> tanh(const Dual<N,T>& a){Dual<N,T> r(std::tanh(a.v));for(size_t k=0;k<N;++k)r.d[k]=(1-r.v*r.v)*a.d[k];return r;}
template<size_t N,class T> Dual<N,T> tan(const Dual<N,T>& a){Dual<N,T> r(std::tan(a.v));for(size_t k=0;k<N;++k)r.d[k]=(1+r.v*r.v)*a.d[k];return r;}
template<size_t N,class T> Dual<N,T> atan(const Dual<N,T>& a){Dual<N,T> r(std::atan(a.v));for(size_t k=0;k<N;++k)r.d[k]=a.d[k]/(1+a.v*a.v);return r;}
template<size_t N,class T> bool finite(const Dual<N,T>& a){if(!std::isfinite(a.v))return false;for(auto v:a.d)if(!std::isfinite(v))return false;return true;}
}
