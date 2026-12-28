// C++17. Pressure-coordinate TOV and both unprojected Hartle metric pairs.
// Input rows: refinement, outer and inner dE/dp, pc, pt/pc, jump fraction, smoothing.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;

using State = array<double,7>;
struct Law {
    double po,pi,eo,k; // [po,pi], E(po), dE/dp on the phase
    double e(double p) const { return eo+k*(p-po); }
};
struct Input {
    int level;
    double ko,ki,pc,f,jump,width;
    vector<Law> phases() const {
        if(f==0) return {{0,pc,1,ko}};
        double pt=f*pc, d=width*min(f,1-f)*pc, eo=1+ko*(pt-d);
        double ei=(1+ko*pt)*(1+jump)+ki*d;
        vector<Law> out={{pt+d,pc,ei,ki}};
        if(d>0) out.push_back({pt-d,pt+d,eo,(ei-eo)/(2*d)});
        out.push_back({0,pt-d,1,ko});
        return out;
    }
};
static void require(bool test){ if(!test)throw runtime_error("unresolved"); }

// Time is log(t), where t=1-p/pc. D means d/d log r. X=4π r²,
// diff=mean density minus local density, H=h_H/X, V=v_H/X²,
// E=eta/X, h=h2/N, v=v2/(NX). These are regular at the centre.
State rate(const State& y,double t,const Law& law,double pc){
    auto [X,diff,H,V,E,h,v]=y;
    double p=pc*(1-t),e=law.e(p),mean=e+diff,f=1-2*X*mean/3;
    require(f>0 && X>0 && diff>=0 && e>0 && p>=0);
    double s0=mean/3+p,g0=s0/f,g=X*g0,alpha0=(e+p)/f,alpha=X*alpha0;
    double k=pc*t/((e+p)*g),eta=X*E,n=E*eta/6,m=2*alpha0/3;
    double Dh=(e+3*p)/s0-2-2*g,DN=2-2*alpha+2*eta;
    return {2*k*X, pc*t*law.k-3*k*diff,
            k*((Dh-2)*H-2*V/s0), k*(-2*g0*H-4*V),
            k*(-E*(eta+5)+alpha0*(4+eta)),
            k*((Dh-DN)*h-2*v/s0+g*X*(m+n)+(m-n)/(2*s0)),
            k*(-2*g0*h+(1+g)*(m+n)-(2+DN)*v)};
}
State add(State y,const State& k,double h){
    for(int i=0;i<7;i++)y[i]+=h*k[i];
    return y;
}
State step(State y,double t,double end,const Law& law,double pc){
    double h=log1p((end-t)/t),mid=sqrt(t*end);
    State a=rate(y,t,law,pc),b=rate(add(y,a,h/2),mid,law,pc);
    State c=rate(add(y,b,h/2),mid,law,pc),d=rate(add(y,c,h),end,law,pc);
    for(int i=0;i<7;i++)y[i]+=h/6*(a[i]+2*b[i]+2*c[i]+d[i]);
    return y;
}
struct Point {
    double A,y,dq; // dq=1-q
    Point(const State& s,double t,const Law& law,double pc){
        double p=pc*(1-t),e=law.e(p),mean=e+s[1],u=p/mean;
        double z=s[0]*mean/3,Z=z/(1-2*z),R=u>0?Z*(1+u)*(1+u)/(5*u):INFINITY;
        A=(Z*(1+u)+5*u/(1+u))/(1+1.2/(1+R));
        y=-expm1(-log1p(R)/12); dq=s[1]/mean;
        require(A>0 && isfinite(A) && z>0 && z<.5 && y>0 && y<=1 && dq>=0 && dq<1);
    }
};
struct Screen {
    double low,high,margin,ymin=0;
    int steps=0,crossings=0;
    Screen(double x,double k){
        low=high=25*x/(11*(1+x));
        margin=10-12*(1+3*x)*k*x/(1+x); // exact central limit of (q-q0)/y
    }
    void sample(const Point& p,bool crossing=false){
        low=min(low,p.A);high=max(high,p.A);
        double y=crossing?.25:p.y,w=1-y,w2=w*w,w4=w2*w2;
        double inner=1+w+w2+w2*w+6*w4/(1+40*y)-p.dq/y;
        double outer=(1-p.dq-w4*w4*w*(1+9*w4))/y;
        // Exact equality uses the union. A genuine crossing also needs both limiting traces.
        double m=crossing?min(inner,outer):(y==.25?max(inner,outer):(y<.25?inner:outer));
        if(m<margin){margin=m;ymin=y;}
    }
};
void solve(const Input& in){
    double pc=in.pc,h=.026/(1<<in.level),t=ldexp(1.,-27-4*in.level);
    auto layers=in.phases();
    double ec=layers.front().e(pc),H=ec+pc,S=ec/3+pc;
    State y={2*pc*t/(H*S),.4*layers.front().k*pc*t,1,-S/2,.8*H,0,H/6};
    Screen sc(pc/ec,layers.front().k);
    for(size_t j=0;j<layers.size();j++){
        auto law=layers[j];
        require(law.k>=1 && law.pi>law.po);
        if(j && in.width==0) y[1]+=in.jump*(1+in.ko*law.pi);
        double end=1-law.po/pc,cap=(end-t)/(32*(1<<in.level));
        require(cap>0);
        Point last(y,t,law,pc);
        sc.sample(last); // both sides of each material join
        while(t<end){
            require(++sc.steps<100000);
            double p=pc*(1-t);
            double dt=min({t*expm1(h*(1+min(4.,.02/t))),cap,
                           h*(law.e(p)+p)/((1+law.k)*pc)});
            double next=min(end,t+dt);
            require(next>t);
            State z=step(y,t,next,law,pc);
            Point cur(z,next,law,pc);
            if((last.y-.25)*(cur.y-.25)<0){
                double a=t,b=next;
                for(int n=0;n<28;n++){
                    double mid=(a+b)/2;
                    Point r(step(y,t,mid,law,pc),mid,law,pc);
                    if((r.y<.25)==(last.y<.25))a=mid;else b=mid;
                }
                sc.sample(Point(step(y,t,b,law,pc),b,law,pc),true);
                sc.crossings++;
            }
            sc.sample(cur);
            t=next;y=z;last=cur;
        }
    }
    // Continuous first-order variables carry the matched exterior tide through the surface drop.
    auto [X,diff,hom,V,E,forced,v]=y;
    double c=X*(1+diff)/3,U=X*V/hom,B=X*(v-V*forced/hom),eta=X*E;
    double r=c/(1-c),r2=r*r,hK=0,vK=0;
    for(int j=121;j>=3;j-=2){
        double a=double(j-1)/(j+2);
        hK=r2*hK+(j+1)*a;
        vK=r2*vK+2*a;
    }
    hK*=r*r2*(1-r2); vK*=r2*r2;
    double D=vK-U*hK,Z=(1-2*c)*U+2*c*(1-c);
    double lambda=8*Z/(15*c*c*D),I=eta/((6+2*eta)*pow(c,3));
    double Q=1+8*pow(c,4)/(5*D)*(36*B/(eta*eta)+1+U*(1+1/c));
    require(hom>0 && D>0 && eta>0 && lambda>0 && I>0 && Q>0 && isfinite(Q+I+lambda));
    cout<<sc.low<<" "<<sc.high<<" "<<sc.margin<<" "<<sc.ymin<<" "<<sc.steps<<" "
        <<sc.crossings<<" "<<c<<" "<<lambda<<" "<<I<<" "<<Q<<"\n";
}
int main(){
    cout<<setprecision(17);
    Input in;
    while(cin>>in.level>>in.ko>>in.ki>>in.pc>>in.f>>in.jump>>in.width){
        try{solve(in);}catch(const runtime_error&){cout<<"unresolved\n";}
    }
}
