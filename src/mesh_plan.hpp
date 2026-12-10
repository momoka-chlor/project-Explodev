#pragma once
#include "star.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace star::mesh {
// The public grid remains in increasing enclosed mass. The planner works from
// the surface in xq, as in mesh_plan::pick_new_points and pick1_dq.
inline std::vector<double> plan(const std::vector<double>& q,
        const std::vector<std::vector<double>>& monitors, const std::vector<double>& tolerance,
        const std::vector<unsigned char>& keep, const std::vector<unsigned char>& force,
        const MeshControls& c, const std::vector<double>& width_cap={},
        const std::vector<double>& shell_mass={}) {
    const int n=static_cast<int>(q.size())-1;
    if(n<2||n>c.max_allowed_nz||tolerance.size()!=size_t(n)||keep.size()!=size_t(n-1)||
       force.size()!=size_t(n)||(!width_cap.empty()&&width_cap.size()!=size_t(n))||
       (!shell_mass.empty()&&shell_mass.size()!=size_t(n)))
        throw std::invalid_argument("mesh plan dimensions");
    for(const auto& f:monitors){
        if(f.size()!=size_t(n))throw std::invalid_argument("mesh monitor dimensions");
        if(!std::all_of(f.begin(),f.end(),[](double x){return std::isfinite(x);}))
            throw std::domain_error("nonfinite mesh monitor");
    }

    std::vector<double> xq(n+1),width(n);
    long double exterior=0.;
    for(int k=0;k<n;++k){
        const int i=n-1-k;
        width[k]=shell_mass.empty()?q[i+1]-q[i]:shell_mass[i];
        exterior+=width[k];
        xq[k+1]=static_cast<double>(exterior);
        if(!(q[i+1]>q[i]&&xq[k+1]>xq[k]&&std::isfinite(xq[k+1])
            &&std::isfinite(tolerance[i])&&tolerance[i]>0.
            &&(width_cap.empty()||width_cap[i]>0.)))
            throw std::domain_error("invalid shell width or mesh tolerance");
    }
    auto eval=[&](const auto& f,int k,double x){
        const int i=n-1-k;
        if(i==0)return f.front();
        const double fraction=(x-xq[k])/(xq[k+1]-xq[k]);
        return f[i]+fraction*(f[i-1]-f[i]);
    };
    auto extent=[&](int first,double start,double end){
        const int i=n-1-first;
        const double allowed=std::min(tolerance[i],tolerance[std::max(0,i-1)]);
        for(const auto& monitor:monitors){
            const double origin=eval(monitor,first,start);
            double left=start, delta_left=0.;
            for(int k=first;k<n&&left<end;++k){
                const double right=std::min(end,xq[k+1]);
                const double delta_right=eval(monitor,k,right)-origin;
                if(std::abs(delta_right)>allowed){
                    const double threshold=std::copysign(allowed,delta_right);
                    end=left+(right-left)*(threshold-delta_left)/(delta_right-delta_left);
                    break;
                }
                left=right;delta_left=delta_right;
            }
        }
        return end;
    };
    std::vector<double> new_xq{0.};
    new_xq.reserve(std::min(c.max_allowed_nz+1,2*n+1));
    int extra=c.max_allowed_nz-n;
    for(int k=0;k<n;){
        const int i=n-1-k;
        const double start=xq[k], next=xq[k+1];
        double maximum=c.max_dq;
        if(k==0)maximum=std::min(maximum,c.max_surface_cell_dq);
        if(k==n-1)maximum=std::min(maximum,c.max_center_cell_dq);
        if(!width_cap.empty())maximum=std::min(maximum,width_cap[i]);
        if(force[i])maximum=std::min(maximum,.5*width[k]);
        const int span=std::min(n,k+4);
        const double end=extent(k,start,std::min(start+maximum,xq[span]));
        const double min_width=c.min_dq_for_split;
        if(extra>0&&end<next-.02*width[k]&&width[k]>=2.*min_width){
            // Snap to a restricted subdivision of the parent to avoid mesh
            // jitter and a sliver at the retained old face.
            const double allowed=std::max(end-start,min_width);
            const int pieces=std::min(extra+1,static_cast<int>(std::ceil(std::min(4.,width[k]/allowed))));
            for(int j=1;j<pieces;++j){
                const double face=start+width[k]*j/pieces;
                if(face-new_xq.back()<min_width||next-face<min_width)break;
                new_xq.push_back(face);--extra;
            }
        }else if(k>0&&k+2<n&&n>8){
            const double merge_end=start+.9*(end-start);
            int last=k+1;
            while(last<span&&last+1<n&&xq[last+1]<=merge_end&&!force[n-1-last]&&!keep[n-1-last]){
                const double merged=xq[last+1]-start;
                if(merged>c.mesh_max_allowed_ratio*std::min(width[k-1],width[last+1]))break;
                if(!width_cap.empty()&&merged>width_cap[n-1-last])break;
                ++last;
            }
            extra+=last-k-1;
            k=last-1;
        }
        new_xq.push_back(xq[k+1]);
        ++k;
    }
    // smooth_new_points: split large neighbours, including those created by merges.
    for(;;){
        int budget=c.max_allowed_nz-static_cast<int>(new_xq.size())+1;
        if(budget<=0)break;
        std::vector<double> next{0.};
        for(size_t i=0;i+1<new_xq.size();++i){
            const double left=new_xq[i],right=new_xq[i+1],dq=right-left;
            const bool too_wide=(i&&dq>c.mesh_max_allowed_ratio*(left-new_xq[i-1]))||
                (i+2<new_xq.size()&&dq>c.mesh_max_allowed_ratio*(new_xq[i+2]-right));
            const double middle=left+.5*dq;
            if(too_wide&&budget>0&&middle-left>=c.min_dq_for_split&&right-middle>=c.min_dq_for_split){
                next.push_back(middle);
                --budget;
            }
            next.push_back(right);
        }
        if(next.size()==new_xq.size())break;
        new_xq.swap(next);
    }
    std::vector<double> faces;
    faces.reserve(new_xq.size());
    for(auto it=new_xq.rbegin();it!=new_xq.rend();++it){
        const auto old=std::lower_bound(xq.begin(),xq.end(),*it);
        if(old!=xq.end()&&*old==*it)faces.push_back(q[n-(old-xq.begin())]);
        else {
            const int zone=int(old-xq.begin())-1;
            const double fraction=(*it-xq[zone])/(xq[zone+1]-xq[zone]);
            const int i=n-zone;
            faces.push_back(q[i]-fraction*(q[i]-q[i-1]));
        }
    }
    for(size_t i=1;i<faces.size();++i)
        if(!(faces[i]>faces[i-1]))throw std::domain_error("unrepresentable planned mass face");
    return faces;
}
}
