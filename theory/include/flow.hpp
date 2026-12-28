#pragma once
#include "center.hpp"
struct Layer{
    I pbase,ebase,k,span;
    bool inverseRadial=false;
    template<class T> Row<T> rhs(const T& t,const Row<T>& y)const{
        auto& x=y[0];auto& z=y[1];auto& a=y[2];auto& h=y[3];auto& w=y[4];
        T rel=T(span)*(T(1.)-t);
        T p=T(pbase)+rel,e=T(ebase)+T(k)*rel,H=e+p;
        T D=T(1.)-T(2.)*z,A=x*e,P=x*p,G=(z+P)/D;
        T F=T(span)/(G*H);
        T R=T(.5)*((x*H-T(2.)*z)/(z+P)-T(2.)*G-a);
        T b=T(2.)*x*H/(T(3.)*D), d=h*h/T(6.);
        T B=(T(2.)*R-T(2.)-T(2.)*h+T(3.)*b)*y[5]
                +(T(1.)+G-(z+P)*R*G)*(b+d)-T(.5)*R*(b-d);
        T radial=inverseRadial ?
             (T(3.)-(A-z)/D-T(3.)*G)*w-T(k)*w*w/H-H*(G*G+T(4.)*G-T(2.)*P/D)
           : T(k)/H-T(3.)*w+((A-z)/D+T(3.)*G)*w+H*(G*G+T(4.)*G-T(2.)*P/D)*w*w;
        return {T(2.)*x*F,(A-z)*F,
          F*(-a*a-((T(1.)-A+P)*a+T(5.)*A+T(9.)*P+T(k)*x*H-T(6.))/D+T(4.)*G*G),
          F*(-h*h-T(3.)*h+x*H*(T(4.)+h)/D),
          F*radial,F*B};
    }
    // Return interval Taylor coefficients through n at every point in (t,y).
    Curve series(I t,const State& y,int n)const{
        Curve r;
        for(int i=0;i<6;i++)r[i]=Poly(y[i]);
        Poly x(t);x.add(1.);
        for(int j=0;j<n;j++){
            degree=j;
            Curve f=rhs(x,r);
            for(int i=0;i<6;i++)r[i].add(f[i].get(j)/(j+1));
        }
        return r;
    }
    bool tube(I t,double h,const State& y,State& wide)const{
        I dt{0,h};
        State init=y;for(auto& u:init)u=I(u.box());auto f=rhs(t,init);
        for(int j=0;j<6;j++)wide[j]=I((init[j]+dt*f[j]).box());
        for(int pass=0;pass<6;pass++){
            for(I& q:wide)q=I((q+range(q.width()*.22+1.e-14)).box());
            if(wide[0].box().l<=0||wide[1].box().l<=0||wide[1].box().h>=.499||(!inverseRadial&&wide[4].box().l<=0))return false;
            auto delta=rhs(t+dt,wide);bool good=true;
            for(int j=0;j<6;j++){
                I z=I((init[j]+dt*delta[j]).box());
                if(!z.box().inside(wide[j].m)) {good=false;wide[j]=join(wide[j],z);}
            }
            if(good)return true;
        }
        return false;
    }
    int advance(State& y,int n,double target,bool log=false)const{
        return observed(y,n,target,[](const Layer&,double,double,const Curve&,const State&){},log);
    }
    template<class Visit>
    int observed(State& y,int n,double target,Visit visit,bool log=false)const{
        assert((pbase.box().l>0 || pbase.zero()) && ebase.box().l>0 && k.box().l>0 && span.box().l>0);
        double t=0,h=1./32.;int steps=0;
        while(t<1.){
            while(t+h>1)h*=.5;
            if(h<1./(1<<28))throw runtime_error("step too small");
            State box;
            if(!tube(t,h,y,box)){h*=.5;continue;}
            auto tail=series(I(t,t+h),box,n+1);
            I hn=1;for(int j=0;j<=n;j++)hn=hn*h;
            double size=0;
            for(int i=0;i<6;i++)size=max(size,(tail[i].a.back()*hn).absmax()/(1.+y[i].absmax()));
            if(size>target){h*=.5;continue;}
#ifdef AFFINE_REBOX
            static_assert(AFFINE_REBOX+6==AFFINE_DIM);
            // Lift the constant interval residue of each state to an
            // independent symbol on this step. This keeps y+h*y' correlated.
            State initial=y;
            for(int i=0;i<6;i++) {
                I& a=initial[i];
                auto m=a.m.mid();
                auto r=(a.m-E(m)).absmax();
                a.m=E(m); a.c[AFFINE_REBOX+i]=E(up(r+a.c[AFFINE_REBOX+i].absmax()));
            }
            auto local=series(t,initial,n);
#else
            auto local=series(t,y,n);
#endif
            State error;
            for(int i=0;i<6;i++){
                error[i]=I((tail[i].a.back()*hn).box());
                y[i]=local[i].eval(h)+error[i];
#ifdef AFFINE_REBOX
                for(int j=AFFINE_REBOX;j<AFFINE_DIM;j++){
                    y[i].m=y[i].m+rangeE(y[i].c[j].absmax());
                    y[i].c[j]=E(0);
                }
#endif
            }
            visit(*this,t,h,local,error);
            steps++;
            t+=h;
            if(size<target/8192 && h<.125)h*=2;
            if(steps>8192)throw runtime_error("too many steps");
        }
        if(log)cerr<<"steps "<<steps<<" state "<<y<<'\n';
        return steps;
    }
};
static I deform(I c,I y){
    I t=2*c;
    assert(t.box().l>0 && t.box().h<.6 && y.absmax()<3);
    // Exact cancellation of the first powers in the exterior formula.
    I term=t,den=(y+3)/10;
    for(int n=6;n<=50;n++){
        den=den-6*(n-6+3*y)*term/((n-3)*(n-2)*(n-1)*n);
        term=term*t;
    }
    den=den+range((term/(1-t)).absmax()); // all omitted coefficients <1
    assert(den.box().l>0);
    return 16*square(1-t)*(2-y+t*(y-1))/(15*den*t*t*t*t*t);
}
