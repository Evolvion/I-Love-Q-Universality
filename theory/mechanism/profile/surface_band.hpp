#pragma once
#include "elementary.hpp"
namespace finalmap {
// The log is taken about the interval constant of the affine form. Bound
// the second derivative on its full range, including the independent symbols.
inline I logarithm(I a){
    E z=a.box();
    if(!(z.l>0))throw domain_error("split logarithm");
    I b=a;b.m=0;
    E tail=square(b.span())/(2*square(z));
    return I(enclosed::ln(a.m))+b*I(E(1)/a.m)-I(tail);
}
template<size_t N> I fit(const int(&coef)[N],I t){
    I a=coef[N-1];
    for(int j=int(N)-2;j>=0;j--)a=coef[j]+t*a;
    return a/100000;
}
struct Checker{
    int na,nx;
    array<array<array<I,25>,13>,5> p{};
    size_t cells=0;
    int dep=0;
    double worst[2]{},lamLo=1.e6,lamHi=0;
    Checker(int a,int b,const vector<Small>& c):na(a),nx(b){
        int n=0;
        for(auto& row:p)for(int j=0;j<=na;j++)for(int k=0;k<=nx;k++){
            const Small w=c[n++];
            assert(w>-(1LL<<56)&&w<(1LL<<56));
            const double x=ldexp(double(w),-52);
            assert(Small(ldexp(x,52))==w);
            row[j][k]=I(x);
        }
    }
    bool one(double a,double b,double u,double v){
        I x(E(a),E(b),0.),y(E(u),0.,E(v));
        I A=(11+7*x)/32;
        I C=A/(1+2*A);
        array<I,25> ca{1,x},cb{1,y};
        for(int k=2;k<=na;k++)ca[k]=2*x*ca[k-1]-ca[k-2];
        for(int k=2;k<=nx;k++)cb[k]=2*y*cb[k-1]-cb[k-2];
        array<I,5> s{};
        for(int i=0;i<5;i++)for(int j=0;j<=na;j++){
            I z=0;
            for(int k=0;k<=nx;k++)z=z+cb[k]*p[i][j][k].m.mid();
            s[i]=s[i]+z*ca[j];
        }
        auto [T,Vmin,Vmax,Lmin,Lmax]=s;
        I w=C/(1-C),W=w*w,fh=0,fv=0;
        if(!w.positive()||w.box().h>exactE(2,5).l)return false;
        for(int j=45;j>=3;j-=2){
            I c=exact(j-1,j+2);
            fh=W*fh+(j+1)*c;fv=W*fv+2*c;
        }
        // Terms start at w^44, j=47. For |w|<=2/5 both omitted tails
        // are at most (2/5)^44 [48/(1-.16)+.32/(1-.16)^2] < 3e-16.
        fh=fh+range(3.e-16);fv=fv+range(3.e-16);
        I D=(fv+T*(1-2*C)/(1-C)*fh)/square(square(1-C));
        if(!D.positive()||!T.positive()||!C.positive())return false;
        I tide=exact(8,15)*(2*(1-C)-T*(1-2*C))/(D*C*square(square(C)));
        I l=logarithm(tide);
        I t=(l-5.5)/4;
#ifdef ONE_SIDED
        constexpr int ic[]={239094,98826,20513,-2903};
        constexpr int qc[]={155483,126403,-1657,-10051,4952};
#else
        constexpr int ic[]={239042,98935,20528,-2956};
        constexpr int qc[]={155715,126265,-1713,-9750,5027};
#endif
        I fI=fit(ic,t),fQ=fit(qc,t);
        double bounds[2]{};
        for(int k=0;k<2;k++){
            I V=k?Vmax:Vmin,L=k?Lmax:Lmin;
            I inertia=A/((6*V+2*A)*C*square(C));
            I Q=1+exact(8,5)*(L/A+1-T*(1+C))/D;
            if(!(V.positive()&&inertia.positive()&&Q.positive()))return false;
            bounds[0]=max(bounds[0],(fI-logarithm(inertia)).absmax());
            bounds[1]=max(bounds[1],(fQ-logarithm(Q)).absmax());
        }
        if(!(bounds[0]<exactE(548,100000).l&&bounds[1]<exactE(985,100000).l))return false;
        for(int i=0;i<2;i++)worst[i]=max(worst[i],bounds[i]);
        lamLo=min(lamLo,tide.box().l);lamHi=max(lamHi,tide.box().h);
        return true;
    }
    void visit(double a,double b,double u,double v,int depth=0){
        dep=max(dep,depth);
        if(depth>32)throw runtime_error("unresolved exterior sign");
        try{
            if(depth>7&&one(a,b,u,v)){
                cells++;return;
            }
        }catch(const domain_error&){}
        if(depth%2==0){
            visit(a-b/2,b/2,u,v,depth+1);
            visit(a+b/2,b/2,u,v,depth+1);
        }else{
            visit(a,b,u-v/2,v/2,depth+1);
            visit(a,b,u+v/2,v/2,depth+1);
        }
    }
    void finish(){
        visit(0,1,0,1);
        cout<<setprecision(12)<<"Exterior pass. Leaves "<<cells<<", depth "<<dep
            <<", Lambda in "<<E(lamLo,lamHi)<<", absolute log errors "<<worst[0]<<" "<<worst[1]<<endl;
        for(int j=0;j<2;j++){
            E err=enclosed::expo(worst[j])-1;
            assert(err.h<exactE(j?99:55,10000).l);
            cout<<(j?"Q":"I")<<" fractional error <= "<<err.h<<endl;
        }
    }
};
}
