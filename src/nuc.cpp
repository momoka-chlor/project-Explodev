#include "tables.hpp"
#include "physics.hpp"
#include "linear.hpp"
#include "x_dual.hpp"
#include "../tools/reaction_rates.h"
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <type_traits>
namespace star {
Mix initial(double z,double initial_helium){
    // MB22 photospheric metal-to-H ratio; untracked elements remain inert.
    constexpr double logeps[]={8.56,7.98,8.77,8.15,7.55,7.59};
    Mix y{};double helium=initial_helium==-1?.249+1.5*z:initial_helium;
    if(!(helium>=0 && helium<=1-z))throw std::invalid_argument("Invalid initial helium mass fraction");
    y[0]=1-helium-z;y[2]=helium/4;
    double rest=z;
    for(int j=3;j<=8;j++){y[j]=z/.0226*std::pow(10.,logeps[j-3]-12);rest-=A[j]*y[j];}
    if(rest<0)throw std::runtime_error("MB22 metal normalization invalid"); y[9]=rest/56;
    return y;
}
namespace {
template<class S> struct Reaction{Mix nu{};int a,b,c,group,channel;S k;double q;};

template<class S> struct ReactionList {
    using R=Reaction<S>;
    std::array<R,32> data{};
    std::size_t used=0;

    void push_back(const R& r){
        if(used>=data.size())
            throw std::logic_error(
                "ReactionList capacity exceeded");
        data[used++]=r;
    }

    R* begin(){return data.data();}
    R* end(){return data.data()+used;}

    const R* begin()const{return data.data();}
    const R* end()const{return data.data()+used;}
};
// Atomic mass excess (MeV), used for net Q; weak losses below are approximate.
constexpr double excess[]={7.289034,14.9312,2.424915,0,2.86344,-4.7370,-7.0419,-13.9336,-21.4928,-60.606};
template<class S> S fraction(S a,S b){
    if(!(std::isfinite(xad::value(a))&&std::isfinite(xad::value(b))&&a>=0&&b>=0))throw std::runtime_error("invalid nuclear branch rates");
    S m=std::max(a,b);return m>0?(a/m)/(a/m+b/m):S(0);
}
}
template<class S> static ReactionList<S> reactions(S rho,S t,S ye,S hydrogen){
    if(t<1e5)return {};
    if(!full_network_tables())throw std::runtime_error("Explodev .s4 pack required");
    S t9=t*1e-9;
    auto raw=[&](int i){
        // The CF88 heavy-ion fits are not valid when extrapolated into a
        // cool PMS envelope (one C12+O16 branch grows without bound there).
        // Their physical contribution below 50 MK is negligible.
        if(i>=S4_RATE_C12C12A && i<=S4_RATE_O16O16P && t<5e7)return S(0.0);
        try{
            if constexpr(std::is_same_v<S,double>)return table_rate(i,t9);
            else {
                const auto rd=table_rate_derivatives(i,t9.v);
                S result(rd.value);
                for(size_t k=0;k<result.d.size();++k)result.d[k]=rd.d_rate_dlnT9*(t9.d[k]/t9.v);
                return result;
            }
        }catch(const std::exception& e){throw std::runtime_error("REACLIB channel "+std::to_string(i)+": "+e.what());}
    };
    ReactionList<S> rx;
    auto add=[&](int a,int b,int c,int g,S k,std::initializer_list<std::pair<int,double>> nu,double loss=0.,int channel=-1){
        if(!std::isfinite(xad::value(k)))throw std::runtime_error("nonfinite effective nuclear rate");
        if(!(k>0))return; Reaction<S> r{};r.a=a;r.b=b;r.c=c;r.group=g;r.channel=channel<0?g:channel;r.k=k;r.q=-loss;
        double baryon=0;for(auto v:nu){r.nu[v.first]+=v.second;r.q-=v.second*excess[v.first];baryon+=v.second*A[v.first];}
        if(std::abs(baryon)>1e-8)throw std::logic_error("nonconservative reaction");rx.push_back(r);
    };
    S pp=raw(S4_RATE_PP);
    add(0,0,-1,0,.5*rho*pp,{{0,-3},{1,1}},.265);
    add(0,0,-1,0,.5*rho*rho*ye*raw(S4_RATE_PEP),{{0,-3},{1,1}},1.445);
    add(1,1,-1,0,.5*rho*raw(S4_RATE_HE3HE3),{{1,-2},{0,2},{2,1}});
    S beec=rho*ye*raw(S4_RATE_BE7EC),bep=rho*hydrogen*raw(S4_RATE_BE7PG);
    S f=fraction(beec,bep), k=rho*raw(S4_RATE_HE3HE4)*hydrogen/(hydrogen+1e-12);
    add(1,2,0,0,k*f/std::max(hydrogen,S(1e-12)),{{1,-1},{0,-1},{2,1}},.81);
    add(1,2,0,0,k*(1-f)/std::max(hydrogen,S(1e-12)),{{1,-1},{0,-1},{2,1}},6.7);
    add(0,1,-1,0,rho*raw(S4_RATE_HEP),{{0,-1},{1,-1},{2,1}},9.6);
    add(0,3,-1,1,rho*raw(S4_RATE_C12PG),{{0,-2},{3,-1},{4,1}},.71);
    S npa=raw(S4_RATE_N15PA),npg=raw(S4_RATE_N15PG),nf=fraction(npa,npg),nk=rho*raw(S4_RATE_N14PG);
    add(0,4,-1,1,nk*nf,{{0,-2},{4,-1},{3,1},{2,1}},.996);
    add(0,4,-1,1,nk*(1-nf),{{0,-2},{4,-1},{5,1}},.996);
    add(0,5,-1,1,rho*raw(S4_RATE_O16PG),{{0,-2},{5,-1},{4,1},{2,1}},1.0);
    {
        add(2,2,2,2,rho*rho*raw(S4_RATE_TRIPLE_ALPHA)/6,{{2,-3},{3,1}});
        add(3,-1,-1,2,raw(S4_RATE_C12_3A),{{3,-1},{2,3}});
        add(2,4,-1,2,rho*raw(S4_RATE_N14AG),{{2,-1.5},{4,-1},{6,1}},.94,6);
        const int ag[]={S4_RATE_C12AG,S4_RATE_O16AG,S4_RATE_NE20AG,S4_RATE_MG24AG};
        const int ap[]={S4_RATE_C12AP,S4_RATE_O16AP,S4_RATE_NE20AP,S4_RATE_MG24AP};
        const int pg[]={S4_RATE_N15PG,S4_RATE_F19PG,S4_RATE_NA23PG,S4_RATE_AL27PG};
        const int pa[]={S4_RATE_N15PA,S4_RATE_F19PA,S4_RATE_NA23PA,S4_RATE_AL27PA};
        const int ga[]={S4_RATE_O16GA,S4_RATE_NE20GA,S4_RATE_MG24GA,S4_RATE_SI28GA};
        const int gp[]={S4_RATE_O16GP,S4_RATE_NE20GP,S4_RATE_MG24GP,S4_RATE_SI28GP};
        const int iso[]={3,5,6,7,8};
        for(int j=0;j<4;j++){
            int a=iso[j],b=iso[j+1],g=j==0?2:3;
            const int channel[]={3,4,5,7};
            S p=raw(pg[j]),q=raw(pa[j]);
            add(2,a,-1,g,rho*(raw(ag[j])+raw(ap[j])*fraction(p,q)),{{2,-1},{a,-1},{b,1}},0.,channel[j]);
            add(b,-1,-1,g,raw(ga[j])+raw(gp[j])*fraction(q,p),{{b,-1},{a,1},{2,1}},0.,channel[j]);
        }
        add(3,3,-1,3,.5*rho*(raw(S4_RATE_C12C12A)+raw(S4_RATE_C12C12P)+raw(S4_RATE_C12C12N)),{{3,-2},{6,1},{2,1}},0.,8);
        add(3,5,-1,3,rho*raw(S4_RATE_C12O16A),{{3,-1},{5,-1},{7,1},{2,1}},0.,9);
        add(3,5,-1,3,rho*raw(S4_RATE_C12O16P),{{3,-1},{5,-1},{8,1}},0.,9);
        add(5,5,-1,3,.5*rho*(raw(S4_RATE_O16O16A)+raw(S4_RATE_O16O16P)),{{5,-2},{8,1},{2,1}},0.,10);
    }
    return rx;
}
NetworkRates network_rates(double rho,double t,double ye,const Mix& y,const Mix& reference){
    NetworkRates out{}; out.power.y=y;
    auto rx=reactions(rho,t,ye,reference[0]);
    double heat[4]{};
    for(const auto& r:rx){
        double flow=r.k*y[r.a]; if(r.b>=0)flow*=y[r.b]; if(r.c>=0)flow*=y[r.c];
        double power=flow*r.q*9.648533212e17;
        heat[r.group]+=power;out.power.channels[r.channel]+=power;
        for(int k=0;k<NISO;k++)out.dydt[k]+=r.nu[k]*flow;
    }
    out.power.pp=heat[0];out.power.cn=heat[1];out.power.he=heat[2];out.power.heavy=heat[3];
    return out;
}
// Exact derivative of the effective network used by the coupled residual.
// Coefficient AD in (lnT,lnrho,Ye,H1); product-rule abundance derivatives
// are independent and avoid division by zero for vanishing species.
NetworkJacobian network_jacobian(double rho,double t,double ye,const Mix& y){
    using D=xad::Dual<4>;
    auto rx=reactions(D::variable(rho,1,rho),D::variable(t,0,t),D::variable(ye,2),D::variable(y[0],3));
    NetworkJacobian out{};
    for(const auto& r:rx){
        int ids[]={r.a,r.b,r.c};
        D flow=r.k*y[r.a];if(r.b>=0)flow*=D(y[r.b]);if(r.c>=0)flow*=D(y[r.c]);
        if(!xad::finite(flow))throw std::domain_error("nonfinite analytic nuclear derivative");
        std::array<double,NISO> dx{};dx[0]=flow.d[3];
        for(int j=0;j<3;j++)if(ids[j]>=0){
            double d=r.k.v;for(int k=0;k<3;k++)if(k!=j&&ids[k]>=0)d*=y[ids[k]];
            dx[ids[j]]+=d/A[ids[j]];
        }
        const double heat=r.q*9.648533212e17;
        for(size_t j=0;j<3;++j){out.thermal_power[j]+=flow.d[j]*heat;for(int k=0;k<NISO;++k)out.thermal_rates[j][k]+=r.nu[k]*flow.d[j];}
        for(int j=0;j<NISO;++j){out.abundance_power[j]+=dx[j]*heat;for(int k=0;k<NISO;++k)out.abundance_rates[j][k]+=r.nu[k]*dx[j];}
    }
    return out;
}
Burn burn(double rho,double t,double ye,const Mix& old,double dt){
    if(t<1e5)return {old,0,0};
    auto rx=reactions(rho,t,ye,old[0]);
    Mix y=old;double heat[4]{}; std::array<double,NPOWER> channels{};
    for(int iter=0;iter<100;iter++){
        double jac[NISO][NISO]={},b[NISO][1]={};std::fill(heat,heat+4,0);channels.fill(0);
        for(int i=0;i<NISO;i++){jac[i][i]=1;b[i][0]=old[i]-y[i];}
        for(auto& r:rx){
            int ids[]={r.a,r.b,r.c}; double flow=r.k;
            for(int j:ids)if(j>=0)flow*=y[j];
            const double power=flow*r.q*9.648533212e17;
            heat[r.group]+=power;
            channels[r.channel]+=power;
            double flow_derivative[3]{};
            for(int j=0;j<3;j++)if(ids[j]>=0){
                double d=r.k;
                for(int k=0;k<3;k++)if(k!=j&&ids[k]>=0)d*=y[ids[k]];
                flow_derivative[j]=d;
            }
            for(int i=0;i<NISO;i++)if(r.nu[i]){
                const double abundance_factor=r.nu[i]*dt;
                b[i][0]+=abundance_factor*flow;
                for(int j=0;j<3;j++)if(ids[j]>=0)
                    jac[i][ids[j]]-=abundance_factor*flow_derivative[j];
            }
        }
        try{eliminate(jac,b);}catch(const std::runtime_error& e){throw std::runtime_error(std::string("network abundance Jacobian: ")+e.what());}
        double norm=0,lambda=1;
        for(int i=0;i<NISO;i++){norm=std::max(norm,std::abs(b[i][0])/(1e-14+std::abs(y[i])));if(b[i][0]<-y[i]&&y[i]>1e-25)lambda=std::min(lambda,.9*y[i]/(-b[i][0]));}
        if(norm<1e-8){
            for(double v:heat)if(!std::isfinite(v))throw std::runtime_error("nonfinite nuclear heating");
            double baryon=0,initial_baryon=0;for(int i=0;i<NISO;i++){baryon+=A[i]*y[i];initial_baryon+=A[i]*old[i];}
            if(std::abs(baryon-initial_baryon)>1e-9)throw std::runtime_error("nuclear mass conservation failure");
            return {y,heat[0],heat[1],heat[2],heat[3],channels};
        }
        for(int i=0;i<NISO;i++)y[i]=std::max(0.,y[i]+lambda*b[i][0]);
    }
    throw std::runtime_error("network Newton failed");
}

}
