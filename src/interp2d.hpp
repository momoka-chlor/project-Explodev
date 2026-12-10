#pragma once
#include "interp1d.hpp"
namespace star::interp {
// Separable monotone cubic surface; analytic first derivatives including
// the dependence of the outer limiter slopes on the inner coordinate.
template<class F> Jet monotone_surface(const std::vector<double>& q,const std::vector<double>& t,Jet x,Jet y,F f,bool steffen=false){
    return pchip(q,x,[&](size_t i){return pchip(t,y,[&](size_t j){return Jet(f(i,j));},steffen);},steffen);
}
// Clamped tensor-product bicubic spline with zero endpoint first derivatives.
// Storage is [x_index * ny + y_index], coefficient order f, fxx, fyy, fxxyy.
struct BicubicCoefficients {std::vector<double> xx,yy,xxyy;};
struct BicubicValue {double f=0,dx=0,dy=0;};
template<class F> BicubicCoefficients bicubic_coefficients(const std::vector<double>& x,const std::vector<double>& y,F f){
 const size_t nx=x.size(),ny=y.size();
 if(nx<2||ny<2)throw std::invalid_argument("bicubic axis too short");
 BicubicCoefficients out;out.xx.resize(nx*ny);out.yy.resize(nx*ny);out.xxyy.resize(nx*ny);
 std::vector<double> line(nx),second;
 for(size_t j=0;j<ny;j++){for(size_t i=0;i<nx;i++)line[i]=f(i,j);clamped_spline_second(x,line,second);for(size_t i=0;i<nx;i++)out.xx[i*ny+j]=second[i];}
 line.resize(ny);
 for(size_t i=0;i<nx;i++){
  for(size_t j=0;j<ny;j++)line[j]=f(i,j);clamped_spline_second(y,line,second);for(size_t j=0;j<ny;j++)out.yy[i*ny+j]=second[j];
  for(size_t j=0;j<ny;j++)line[j]=out.xx[i*ny+j];clamped_spline_second(y,line,second);for(size_t j=0;j<ny;j++)out.xxyy[i*ny+j]=second[j];
 }
 return out;
}
struct SplineBasis {double a[2],b[2],da[2],db[2];};
inline SplineBasis spline_basis(double t,double h){
 double u=1-t;return {{u,t},{h*h*(u*u*u-u)/6,h*h*(t*t*t-t)/6},{-1/h,1/h},{h*(1-3*u*u)/6,h*(3*t*t-1)/6}};
}
template<class F> BicubicValue bicubic_evaluate(const std::vector<double>& x,const std::vector<double>& y,double u,double v,F f){
 if(x.size()<2||y.size()<2||!std::isfinite(u)||!std::isfinite(v))throw std::domain_error("invalid bicubic query");
 auto bin=[](const auto& a,double z){return size_t(std::clamp<std::ptrdiff_t>(std::upper_bound(a.begin(),a.end(),z)-a.begin()-1,0,a.size()-2));};
 const bool cx=u<x.front()||u>x.back(),cy=v<y.front()||v>y.back();
 u=std::clamp(u,x.front(),x.back());v=std::clamp(v,y.front(),y.back());
 const auto i=bin(x,u),j=bin(y,v);const double hx=x[i+1]-x[i],hy=y[j+1]-y[j];
 const auto a=spline_basis((u-x[i])/hx,hx),b=spline_basis((v-y[j])/hy,hy);BicubicValue out;
 for(int k=0;k<2;k++)for(int l=0;l<2;l++){
  const double q=f(i+k,j+l,0),xx=f(i+k,j+l,1),yy=f(i+k,j+l,2),xy=f(i+k,j+l,3);
  out.f+=a.a[k]*b.a[l]*q+a.b[k]*b.a[l]*xx+a.a[k]*b.b[l]*yy+a.b[k]*b.b[l]*xy;
  out.dx+=a.da[k]*b.a[l]*q+a.db[k]*b.a[l]*xx+a.da[k]*b.b[l]*yy+a.db[k]*b.b[l]*xy;
  out.dy+=a.a[k]*b.da[l]*q+a.b[k]*b.da[l]*xx+a.a[k]*b.db[l]*yy+a.b[k]*b.db[l]*xy;
 }
 if(cx)out.dx=0;if(cy)out.dy=0;return out;
}
}
