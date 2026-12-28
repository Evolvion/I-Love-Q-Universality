// Numerical tabulated-EOS check. The independent variable increases by
// dp/(energy+p) on descent in pressure. No model selection uses the errors.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using std::array;
using State = array<double,5>; // 4 pi r², m/(4 pi r³), t, eta, B
constexpr double light=2.99792458e10, G=6.67430e-8, solar=1.98841e33;
struct Node {double p,e;};
void ensure(bool b,const char* msg) { if(!b)throw std::runtime_error(msg); }

State rhs(const State& F,Node n){
    auto [V,b,t,h,B]=F;
    auto [p,e]=n;
    double f=1-2*V*b, s=V*(b+p), g=s/f, a=(e+p)/(b+p), d=(3*b-e)/(b+p);
    double al=a*g, m0=2*al/3, n0=h*h/6;
    ensure(f>0 && g>0 && b>0,"metric");
    return {2*f/(b+p), (e-3*b)/g,
            (2/f+t*(-3+2*d+(2+a)*g-2*t))/g,
            (-h*h-3*h+al*(4+h))/g,
            ((-2*t-2-2*h+2*al)*B + (1+g+t*s*g)*(m0+n0)+t*(m0-n0)/2)/g};
}
State shift(State f,const State& k,double h){
    for(int i=0;i<5;i++)f[i]+=h*k[i];
    return f;
}
// The enthalpy coordinate is evaluated locally, from the low end.
// This avoids subtracting two almost equal global enthalpies near the surface.
struct Segment{
    Node base,top;
    double k,depth;
    Segment(Node a,Node b):base(a),top(b){
        ensure(b.p>a.p && b.e>a.e && a.e>0,"nonmonotone");
        k=(b.e-a.e)/(b.p-a.p);
        depth=std::log1p((1+k)*(b.p-a.p)/(a.e+a.p))/(1+k);
        ensure(depth>0,"depth");
    }
    Node point(double h) const {
        if(h<=0)return base;
        if(h>=depth)return top;
        double dp=(base.e+base.p)*std::expm1((1+k)*h)/(1+k);
        return {base.p+dp,base.e+k*dp};
    }
    State step(const State& y,double h,double l)const{
        double dt=h-l;
        Node mid=point((h+l)/2);
        auto k1=rhs(y,point(h));
        auto k2=rhs(shift(y,k1,dt/2),mid);
        auto k3=rhs(shift(y,k2,dt/2),mid);
        auto k4=rhs(shift(y,k3,dt),point(l));
        State out=y;
        for(int i=0;i<5;i++)out[i]+=dt/6*(k1[i]+2*(k2[i]+k3[i])+k4[i]);
        return out;
    }
};
struct Position{
    double A,logw,q;
    Position(const State& y,Node n){
        double z=y[0]*y[1],Z=z/(1-2*z),u=n.p/(3*y[1]);
        q=n.e/(3*y[1]);
        logw=(u==0)?-INFINITY:-std::log1p(Z*(1+u)*(1+u)/(5*u))/12;
        A=(Z*(1+u)+5*u/(1+u))/(1+1.2*std::exp(12*logw));
        ensure(std::isfinite(A) && q>0 && logw<0,"coordinates");
    }
};
struct Screen{
    double amin,amax,central,minq,w_min=1,c2=0,qmax=1;
    int seams=0;
    Screen(Node c,double k){
        double u=c.p/c.e;
        amin=amax=25*u/(11*(1+u));
        central=minq=10-12*(1+3*u)*u*k/(1+u);
    }
    void margin(double m,double w){
        if(m<minq){minq=m;w_min=w;}
    }
    void add(const Position& x){
        amin=std::min(amin,x.A);amax=std::max(amax,x.A);
        qmax=std::max(qmax,x.q);
        if(!std::isfinite(x.logw))return;
        double y=-std::expm1(x.logw);
        double lower=x.logw>std::log(.75) ?
            4*x.logw+std::log1p(34*y)-std::log1p(40*y) :
            9*x.logw+std::log1p(9*std::exp(4*x.logw));
        margin((std::log(x.q)-lower)/y,std::exp(x.logw));
    }
    void seam(const Segment& seg,const State& y,double hi,double lo,bool inner){
        // At a crossing both one-sided limits matter. Use the larger floor.
        double start=hi, q=0;
        for(int j=0;j<39;j++){
            double h=(hi+lo)/2;
            auto at=Position(seg.step(y,start,h),seg.point(h));
            q=at.q;
            if((at.logw>std::log(.75))==inner)hi=h;
            else lo=h;
        }
        double w=.75, bound=std::max(std::pow(w,4)*9.5/11,std::pow(w,9)*(1+9*std::pow(w,4)));
        margin(4*std::log(q/bound),w);
        seams++;
    }
};
void run(const std::vector<Node>& law,double pc,int refine){
    size_t i=1;
    while(i<law.size() && law[i].p<pc)i++;
    ensure(i<law.size(),"off_table");
    Node top=law[i],low=law[i-1];
    if(pc<top.p)top={pc,low.e+(top.e-low.e)*((pc-low.p)/(top.p-low.p))};
    Segment inner(low,top);
    Screen check(top,inner.k);
    double x=std::min(1e-8/(refine*refine),inner.depth*.02);
    ensure(x>0,"start");
    double V=2*x/(top.e/3+top.p),alpha=V*(top.e+top.p);
    State y={V,top.e/3-inner.k*(top.e+top.p)*x/5,.5,.8*alpha,alpha/6};
    // The t=.5 start error is O(x) and decays outward. Repeat from x/16.
    double h=inner.depth-x;
    Position pos(y,inner.point(h));
    check.add(pos);
    int steps=0;
    for(;;){
        Segment seg(low,top);
        check.c2=std::max(check.c2,1/seg.k);
        int n=refine;
        for(int j=1;j<=n;j++){
            double limit=seg.depth*(n-j)/n;
            while(h>limit){
                double l=std::max(limit,h-.04*x/refine);
                ensure(l<h && ++steps<2000000,"step");
                State next=seg.step(y,h,l);
                Position after(next,seg.point(l));
                bool in=pos.logw>std::log(.75);
                if(in!=(after.logw>std::log(.75)))check.seam(seg,y,h,l,in);
                check.add(after);
                x+=h-l; h=l; y=next;pos=after;
            }
        }
        if(--i==0)break;
        top=low;low=law[i-1];h=Segment(low,top).depth;
    }
    auto [Vf,b,t,eta,B]=y;
    double C=Vf*b, u=C/(1-C), H=0,K=0;
    for(int j=3;j<=105;j+=2){
        double term=std::pow(u,j)*(j-1)/(j+2);
        H+=(1-u*u)*(j+1)*term; K+=2*u*term;
    }
    double D=K+C*t*H;
    double R=std::sqrt(Vf/(4*std::acos(-1.)))*light/std::sqrt(G*1.e15);
    double M=C*R*light*light/G/solar;
    double L=8*(2*C*(1-C)-(1-2*C)*C*t)/(15*C*C*D);
    double I=eta/((6+2*eta)*C*C*C);
    double Q=1+8*std::pow(C,4)/(5*D)*(36*B/(eta*eta)+1-t*(1+C));
    ensure(L>0 && I>0 && Q>0 && std::isfinite(L+I+Q+M+R),"response");
    std::cout<<"ok";
    for(double z:{M,R/1e5,C,L,I,Q,check.amin,check.amax,check.central,check.minq,
                  check.w_min,check.qmax,check.c2})std::cout<<" "<<z;
    std::cout<<" "<<steps<<" "<<check.seams<<"\n";
}
int main(){
    std::cout<<std::setprecision(17);
    std::ios::sync_with_stdio(false);
    int n,m;
    while(std::cin>>n>>m){
        std::vector<Node> law(n);
        for(auto& row:law)if(!(std::cin>>row.p>>row.e))return 2;
        for(int j=0;j<m;j++){
            double p;int r;
            if(!(std::cin>>p>>r) || r<1 || p<=0)return 3;
            try{run(law,p,r);}catch(std::exception& e){std::cout<<e.what()<<"\n";}
        }
    }
    return std::cin.eof()?0:4;
}
