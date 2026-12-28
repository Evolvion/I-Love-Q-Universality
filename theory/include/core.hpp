#pragma once
#include "elementary.hpp"
// Only for checking the central-density hypothesis of the reference profiles.
// The shell comparison itself has no EOS or pressure input.
namespace profiles {
using namespace enclosed;
inline E solar(){return E(198841)*1.e14*1.e14;}
inline E geo(){return (E(66743.)/1.e12)*solar()/square(E(29979245800.))/1.e5;}
inline E meanDensity(E r_km,E m_solar){
    E pi(3.14159265358979,3.14159265358980);
    return 3*m_solar*solar()/(4*pi*r_km*r_km*r_km*1.e15*1.e15);
}
inline E central(E p, int lp,int g1,int g2,int g3){
    // Variables p, rho, epsilon are in 1e15 g/cm^3 with c factors absorbed.
    const E unit(1.e15);
    E g[]={exactE(158425,100000),exactE(128733,100000),exactE(62223,100000),
           exactE(135692,100000),exactE(g1,1000),exactE(g2,1000),exactE(g3,1000)};
    E r[]={0,E(244034)*100/unit,E(378358)*1.e6/unit,E(262780)*1.e7/unit,
           0,powpos(10,exactE(-3,10)),1};
    E k[]={E(680110)/1.e14,E(106186)/1.e11,exactE(532697,10000),E(399874)/1.e13,0,0,0};
    for(int i=0;i<4;i++)k[i]=k[i]*powpos(unit,g[i]-1);
    E p1=powpos(10,exactE(lp-15000,1000))/square(E(29979245800.));
    k[4]=p1/powpos(r[5],g[4]);k[5]=p1/powpos(r[5],g[5]);k[6]=k[5];
    r[4]=powpos(k[3]/k[4],1/(g[4]-g[3]));
    E a=0;
    for(int i=0;i<7;i++){
        if(i>0){
            assert(r[i].l>r[i-1].h);
            a=a+k[i-1]*powpos(r[i],g[i-1]-1)/(g[i-1]-1)
              -k[i]*powpos(r[i],g[i]-1)/(g[i]-1);
        }
        if(i<6){
            E next=k[i+1]*powpos(r[i+1],g[i+1]);
            if(p.l>next.h)continue;
            assert(p.h<next.l);
        }
        E rho=powpos(p/k[i],1/g[i]);
        assert(rho.l>r[i].h && (i==6 || rho.h<r[i+1].l));
        return (1+a)*rho+p/(g[i]-1);
    }
    throw runtime_error("unreachable EOS segment");
}
}
