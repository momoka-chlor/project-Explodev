#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>
namespace star::numerics::mesh {
inline double pick1_dq(const std::vector<double>& xq,const std::vector<double>& dq,const std::vector<double>& g,const std::vector<double>& tol,int parent,double start,double nextmax,double fallback,double minimum,double xa_floor,double t_floor,int subdivisions,bool is_xa,bool is_logT){
 const int n=int(dq.size());if(parent<0||parent>=n-1||subdivisions<1)throw std::domain_error("pick1_dq invalid parent");
 const double gnew=g[parent+1]+(g[parent]-g[parent+1])*(xq[parent+1]-start)/dq[parent];
 const double dg=std::min(tol[parent],tol[parent+1]),gmax=gnew+dg,gmin=gnew-dg;
 double sum=0.;auto find0=[](double a,double b,double d){if(a==b)return 0.;return -a*d/(b-a);};
 for(int k=parent+1;k<n;++k){
  if(g[k]<=gmax&&g[k]>=gmin){sum+=xq[k-1]>=start?dq[k-1]:xq[k]-start;
   if(sum>=nextmax)break;if(sum>=fallback){sum=fallback;break;}if(k<n-1)continue;
   if(g[k-1]==g[k]){sum=fallback;break;}const double edge=g[k]>g[k-1]?gmax:gmin;const double next=find0(g[k-1]-edge,g[k]-edge,dq[k-1]);
   if(next>1.-(start+minimum))sum=fallback;else sum+=next;break;}
  const double edge=g[k]>gmax?gmax:gmin;const double next=find0(g[k-1]-edge,g[k]-edge,dq[k-1]);sum+=next-std::max(0.,start-xq[k-1]);break;
 }
 double end=start+std::max(minimum,sum);int k=int(std::upper_bound(xq.begin(),xq.end()-1,end)-xq.begin())-1;k=std::clamp(k,0,n-1);
 const double sz=dq[k]/subdivisions;int j=std::max(1,int(std::floor(std::min(double(subdivisions),(end-xq[k])/sz))));
 if(k==n-1)j=std::min(j,subdivisions/2);if(j<=0)throw std::domain_error("round_off_xq zero center subdivision");
 double result=std::max({minimum,sz,xq[k]+j*sz-start});if(is_xa)result=std::max(result,xa_floor);if(is_logT)result=std::max(result,t_floor);return result;
}
}
