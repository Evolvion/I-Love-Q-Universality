#pragma once
#include "flow.hpp"
#include "elementary.hpp"
// Forward enclosures of the upper comparison equations in Theorem B.
// X denotes 4*pi*e0*r^2 here. The completion coordinate squared is Y=z/C.
struct Gate{
    double theta=0,delta=0,lim=0,peak=0,cmin=1,cmax=0;
    int cells=0,parts;
    explicit Gate(int n):parts(n){assert(n>0 && (n&(n-1))==0);}
    static E source(E C,E y){
        return exactE(605,100)+C*(-exactE(85,10)+exactE(46,10)*y+C*(-exactE(86,10)+exactE(93,10)*y));
    }
    static E ell(E u){return 2*u*(1+2*u)/square(1+3*u);}
    static E label(E z,E u){return z+(1-2*z)*ell(u);}
    void add(E X,E mean,E p,E e,E dp,bool center){
        using namespace enclosed;
        E z=X*mean/3;if(center)z.l=0;
        E u=p/mean;
        E C(label(z.l,u.l).l,label(z.h,u.h).h);
        assert(C.l>exactE(8,100).h && C.h<exactE(36,100).l && z.h<.49);
        cmin=min(cmin,C.l);cmax=max(cmax,C.h);
        E Y=clamp(z/C,0.,1.),T=root(1-2*z),w=clamp(1-e/mean,0.,1.);
        E dlog=0;
        if(!center)dlog=dp*(1-2*z)/((z+X*p)*(e+p));
        E eq=E(w.h)*source(C.l,Y.h)/4;
        double end=center?eq.h:(theta+(eq-theta)*(1-expo(-4*dlog/T))).h;
        E v=expo(E(max(theta,end)))-1;
        theta=end;
        lim=max(lim,(v+exactE(42,10)*C.h).h);
        E Y2=square(Y),Y5=Y2*Y2*Y;
        E pole=1-Y2*Y*v/(exactE(31,10)-exactE(43,10)*C);
        assert(pole.positive());
        E G=C*(exactE(11,10)-exactE(23,10)*C)+Y5*C*(21*C-2)
            +square(v)*((exactE(18,100)+exactE(9,10)*Y2)/(1+v/2)+exactE(165,100)*Y5/pole);
        E g=(Y2*root(Y)*G).h;
        E b=(exactE(126,10)-18*C+Y*(1+exactE(446,10)*C)).l;
        assert(b.positive() && g.positive());
        E dstar=g/(g+b),mul=maxzero(dlog*w*(1-Y));
        delta=center?dstar.h:(delta+(dstar-delta)*(1-expo(-(g+b)*mul))).h;
        peak=max(peak,delta);cells++;
    }
    void initial(I q,I p,I csK=1){
        E P(p.box().l,q.box().h),e=(1+csK*I(P)).box();
        add(E(0,X0),e,P,e,0.,true);
    }
    void step(const Layer& layer,double t,double h,const Curve& poly,const State& error){
        auto at=[&](int i,double time){
            return poly[i].eval(time).box()+join(E(0),error[i].box());
        };
        E x1=at(0,0.),b1=3*at(1,0.)/x1;
        for(int i=1;i<=parts;++i){
            double dt=i*(h/parts);
            E x2=at(0,dt),b2=3*at(1,dt)/x2;
            // Mean density is nonincreasing, X is increasing. Hulling endpoint
            // values is therefore valid even across a sharp density jump.
            E X(x1.l,x2.h),mean(b2.l,b1.h);
            I q=layer.span*(1-I(t+(i-1)*(h/parts),t+dt));
            E p=enclosed::maxzero((layer.pbase+q).box());
            E e=(layer.ebase+layer.k*q).box();
            add(X,mean,p,e,(layer.span*(h/parts)).box(),false);
            x1=x2;b1=b2;
        }
    }
    void show() const{
        cout<<"  subcells "<<cells<<" label "<<E(cmin,cmax)<<" lim upper "<<lim
            <<" max delta+ upper "<<peak<<endl;
        assert(lim<exactE(29,10).l && peak<exactE(1,10).l);
    }
};
