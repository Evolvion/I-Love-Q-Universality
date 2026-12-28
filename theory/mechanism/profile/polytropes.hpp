#pragma once
#include "elementary.hpp"
using namespace enclosed;
// Continuous crust joins are the pressure intersections, not rounded densities.
struct Law{
    string name;
    E r[7],g[7],k[7],a[7];  // a = 1 + Read's energy offset
    Law(string eos):name(eos){
        constexpr int ids[][4]={{34669,2909,2246,2144},{34495,3446,3572,2887},
                                {34031,2519,3791,3660},{34437,3514,3130,3168},
                                {34384,3005,2988,2851},{34269,2830,3445,3348},
                                {34858,3224,3033,1325},{34616,4070,2411,1890}};
        int n=(eos=="H4"?0:eos=="MPA1"?1:eos=="WFF1"?2:eos=="ENG"?3:
               eos=="SLy"?4:eos=="APR4"?5:eos=="MS1"?6:eos=="ALF2"?7:-1);
        assert(n>=0);
        const auto& d=ids[n];
        g[0]=exactE(158425,100000);g[1]=exactE(128733,100000);
        g[2]=exactE(62223,100000);g[3]=exactE(135692,100000);
        for(int i=4;i<7;i++)g[i]=exactE(d[i-3],1000);
        k[0]=E(680110)/1.e14;k[1]=E(106186)/1.e11;
        k[2]=exactE(532697,10000);k[3]=E(399874)/1.e13;
        for(int i=0;i<4;i++)k[i]=k[i]*powpos(1.e15,g[i]-1);
        E p=powpos(10,exactE(d[0]-15000,1000))/square(E(29979245800.));
        r[0]=0;r[5]=powpos(10,exactE(-3,10));r[6]=1;
        k[4]=p/powpos(r[5],g[4]);k[5]=p/powpos(r[5],g[5]);k[6]=k[5];
        for(int i=1;i<=4;i++)r[i]=powpos(k[i-1]/k[i],1/(g[i]-g[i-1]));
        a[0]=1.;
        for(int i=1;i<7;i++){
            assert(r[i].l>r[i-1].h);
            a[i]=a[i-1]+k[i-1]*powpos(r[i],g[i-1]-1)/(g[i-1]-1)
                    -k[i]*powpos(r[i],g[i]-1)/(g[i]-1);
            assert(H(i,r[i]).positive());
        }
    }
    E p(int i,E rho)const{return k[i]*powpos(rho,g[i]);}
    E H(int i,E rho)const{return a[i]*rho+g[i]*p(i,rho)/(g[i]-1);}
    E velocity(int i,E rho)const{return g[i]*p(i,rho)/H(i,rho);}
    int find(E rho)const{
        int i=6;
        while(i>0 && rho.h<r[i].l)--i;
        assert(rho.l>r[i].h);
        return i;
    }
};
