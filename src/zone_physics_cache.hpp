#pragma once

#include "physics.hpp"
#include "banded.hpp"
#include "y_schur.hpp"
#include "z_linear_policy.hpp"
#include "x_dual.hpp"
#include "pre_ms.hpp"
#include <array>
#include <algorithm>
#include <cstddef>
#include <utility>
#include <cstring>
#include <vector>

namespace star::zone_physics {

// All keys consist of initialized doubles. Compare their representations,
// including signed zero, without a tolerance or a lossy state hash.
template<std::size_t N,class Value>
struct Memo {
    using Key=std::array<double,N>;
    Key inputs{};
    Value value{};
    bool present=false;

    const Value* find(const Key& key) const {
        return present&&std::memcmp(inputs.data(),key.data(),N*sizeof(double))==0
            ?&value:nullptr;
    }

    template<class Compute>
    const Value& get(const Key& key,Compute compute){
        if(const auto* hit=find(key))return *hit;
        Value updated=compute(); // Keep the previous entry if the physics throws.
        inputs=key;
        value=std::move(updated);
        present=true;
        return value;
    }
};

template<std::size_t N,class Value,class Compute>
const Value& reuse_or_get(const Memo<N,Value>& baseline,Memo<N,Value>& target,
                         const typename Memo<N,Value>::Key& inputs,Compute compute){
    if (&baseline!=&target) {
        if(const auto* hit=baseline.find(inputs))return *hit;
    }
    return target.get(inputs,compute);
}

template<std::size_t N,std::size_t... GroupSizes>
auto key(const std::array<double,N>& scalars,const std::array<double,GroupSizes>&... groups){
    std::array<double,N+(GroupSizes+...+0)> inputs;
    auto at=std::copy(scalars.begin(),scalars.end(),inputs.begin());
    ((at=std::copy(groups.begin(),groups.end(),at)),...);
    return inputs;
}
using ThermalKey=std::array<double,2+NISO>;
inline ThermalKey thermal_key(double rho,double t,const Mix& y){
    return key(std::array{rho,t},y);
}

struct Microphysics {
    Memo<2+NISO,Gas> eos_result;
    double kappa=0.;
    unsigned long long opacity_revision=0;
    bool have_kappa=false;

    const Gas& thermo(const ThermalKey& inputs,double rho,double t,const Mix& y){
        return eos_result.get(inputs,[&]{
            const auto gas=eos(rho,t,y);
            have_kappa=false;
            return gas;
        });
    }
    double opacity_for_thermo(unsigned long long revision,double rho,double t,const Gas& gas,const Mix& y){
        if(!have_kappa||opacity_revision!=revision){
            kappa=opacity(rho,t,gas.ne,y);
            opacity_revision=revision;
            have_kappa=true;
        }
        return kappa;
    }
};

struct LocalTransport {
    Memo<5,double> radiative;
    Memo<13,MLTResult> mlt;
};

struct FaceTransport {
    double gradient=0.;
    MLTResult mlt{};
};
using FaceCache=Memo<26,FaceTransport>;
using HeatCache=Memo<6+2*NISO,double>;

struct EquationCache {
    FaceCache transport;
    HeatCache heat;
};

struct MixingLocal {
    double hp=0.,mid=0.,excess=0.,convection=0.,diffusion=0.;
    bool convective=false;
    int kind=0;
    MLTResult mlt{};
};

struct RotationalDiffusion {
    double hydro=0.,magnetic=0.,viscosity=0.,mu2=0.;
    std::array<double,5> components{};
};

struct RateCache {
    Memo<3+NISO,NetworkRates> nuclear;
    Memo<2+NISO,NeutrinoLosses> cooling;
};

struct ZonePhysicsCache {
    Microphysics current,trial;
    // Additional EOS calls for the local Ledoux stencil at fixed rho,T.
    std::array<Memo<2+NISO,Gas>,2> composition;
    LocalTransport center,trial_center;
    EquationCache equation;
    // Only the task for this column zone writes these scratch entries.
    std::array<EquationCache,3> trial_equations;
    Memo<12+2*NISO,double> face_ledoux;
    Memo<17,MixingLocal> local_mixing;
    Memo<17,RotationalDiffusion> rotation;
    Memo<8,double> overshoot;
    RateCache rates,trial_rates;
    Memo<4+NISO,Burn> predictor_burn;
};

struct MixingWorkspace {
    std::vector<double> hp,raw_conv,conv,mid,excess,raw_diffusion;
    std::vector<int> raw_kind; // local classification before TDC, topology and overshoot
    std::vector<unsigned char> convective;
    std::vector<int> left,right;
    std::vector<double> outward_ref,inward_ref,outward_d,inward_d,outward_hp,inward_hp;
    std::vector<double> hydro,magnetic_d,magnetic_nu,chemical,smoothing,raw_rotation,mu2,rot_D;
    std::vector<std::array<double,6>> rotation_components;
};

struct MatrixEntry {int row,col;double v;};
struct JacobianMicroBundle {
    using D=xad::Dual<4+NISO>;
    std::array<D,8> thermo_opacity{};
    std::array<Mix,4+NISO> rates{};
    D source{};
    bool table_hit=false;int hot_mode=0;
};
struct CoupledWorkspace {
    std::vector<double> face_mass,face_coeff,source;
    std::vector<Mix> scales,flux,rates;
    std::vector<std::array<double,5+2*NISO>> residual,trial_residual;
    std::vector<double> residual_norm;
    std::vector<std::array<double,4>> line_x;
    std::vector<Mix> line_y,line_q;
    std::vector<unsigned char> trial_valid;
    std::vector<std::vector<MatrixEntry>> matrix_entries;
    DirectBandFactor direct_factor;
    ParallelSchurFactor schur_factor;
    AdaptiveLinearPolicy linear_policy;
    std::vector<Memo<2+NISO,JacobianMicroBundle>> derivatives;
    unsigned long long z_derivative_hits=0;
    unsigned long long z_cooldown_skips=0,z_cooldowns=0,z_helm_zones=0,z_blend_zones=0;
    double audit_seconds=0.,jac_seconds=0., equil_seconds=0., lu_seconds=0., solve_seconds=0.;
    double residual_seconds=0.;
    unsigned long long factors=0, solves=0, residual_calls=0;
    unsigned long long x_table_zones=0,x_mixed_zones=0,x_fd_zones=0;
    unsigned long long y_attempts=0,y_factors=0,y_factor_fallback=0,y_solve_fallback=0,y_solves=0,y_skipped=0;
    double y_factor_seconds=0.,y_solve_seconds=0.;
};
struct Workspace {
    std::vector<ZonePhysicsCache> zones;
    MixingWorkspace mixing;
    CoupledWorkspace coupled;
    unsigned long long table_revision=0,opacity_revision=0;
    bool bound=false;

    void bind(std::size_t count,unsigned long long table,unsigned long long opacity){
        if(!bound||table_revision!=table){
            for(auto& zone:zones)zone=ZonePhysicsCache{};
            coupled.derivatives.clear();
            table_revision=table;
            bound=true;
        }
        // Transport records depend on the actual kappa and their own inputs.
        // Only the microphysics opacity needs the provider's revision.
        if(opacity_revision!=opacity)coupled.derivatives.clear();
        opacity_revision=opacity;
        if(zones.size()<count)zones.resize(count);
    }
};
}
