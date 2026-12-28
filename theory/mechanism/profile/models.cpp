// Membership of entire central-density intervals, including layer crossings.
#include "polytropes.hpp"
#include <tuple>
#include <sstream>
using namespace enclosed;
constexpr int order=5;
struct StepError:runtime_error{using runtime_error::runtime_error;};
void require(bool a,string s){if(!a)throw StepError(s);}
E twelfth(E y){
    auto power12=[](E v){return square(square(v)*square(square(v)));};
    if(y.l<=0)throw StepError("root");
    double l=pow(y.l,1./12)*(1.-1.e-12), h=pow(y.h,1./12)*(1.+1.e-12);
    require(l>0&&power12(l).h<y.l&&power12(h).l>y.h,"root proposal");
    return {l,h};
}
struct Stats{
    E masses,compact,background;
    size_t cells=0,steps=0;
    double vmax=0,margin=10,Y=0,Ypeak=0;
    void add(E& a,E b){
        if(a.l==0&&a.h==0)a=b;else a=join(a,b);
    }
    void merge(const Stats& s){
        add(masses,s.masses);add(compact,s.compact);add(background,s.background);
        steps+=s.steps;cells+=s.cells;
        Ypeak=max(Ypeak,s.Ypeak);vmax=max(vmax,s.vmax);margin=min(margin,s.margin);
    }
    void test(E lower,const string& name){
        if(!(lower.l>0)){
            ostringstream z;z<<name<<" "<<lower;throw StepError(z.str());
        }
        margin=min(lower.l,margin);
    }
    void sound(E v){require(v.l>0&&v.h<1.,"sound");vmax=max(v.h,vmax);}
    void band(E X,E B,E p,E e,E K,E w){
        E z=X*B/3,f=1-2*z;
        require(f.l>0&&B.l>0,"horizon");
        E Z=z/f,u=p/B,T=1+u,coef=B*square(T)/(15*u*f);
        E P=1/(1+coef*X),R=twelfth(P),y=1-R;
        E A=(Z*T+5*u/T)/(1+exactE(6,5)*P);
        add(background,A);test(A-.125,"small A");test(.5625-A,"large A");
        E q=e/B,r2=square(R),r4=square(r2);
        if(y.l<=.25){
            E L;
            if(K.l>0){
                E sum=1;for(int m=0;m<11;m++)sum=1+R*sum;
                L=K*sum/(B*coef*P);
            }else{
                require(y.l>0,"inner y");
                L=w/(B*y);
            }
            test(L-1-R-exactE(2,3)*r2,"bulk upper");
            test(1+R+r2+R*r2+6*r4/(1+40*y)-L,"bulk lower");
        }
        if(y.h>=.25){
            E r7=r4*r2*R;
            test(3.5-q/r7,"outer upper");
            test(q/(r7*r2)-(1+9*r4),"outer lower");
        }
    }
};
// X=4*pi*r^2, B=mean density, w=B-e. The time is log(rho_start/rho).
struct Star{E x,w;};
struct Material{E rho,p,H,e,V,g,a;};
Material material(const Law& L,int i,E r,E p){
    E g=L.g[i],a=L.a[i],H=a*r+g*p/(g-1);
    return {r,p,H,H-p,g*p/H,g,a};
}
E speed(E x,E B,E p,E V){return 2*V*(1-2*x*B/3)/(B/3+p);}
Material full_layer(const Law& L,E r){
    int i=L.find(E(r.l));int j=L.find(E(r.h));
    E Pl=L.p(i,r.l),Pu=L.p(j,r.h),Hl=L.H(i,r.l),Hu=L.H(j,r.h);
    E P=join(Pl,Pu),H=join(Hl,Hu),e=join(Hl-Pl,Hu-Pu),gam=L.g[i];
    for(int k=i+1;k<=j;k++)gam=join(gam,L.g[k]);
    return {r,P,H,e,gam*P/H,gam,0};
}
// A linear upper solution for the regular zero-frequency displacement ratio.
struct Radial{
    E V,g,Hs,force;
    Radial(E X,E B,E p,E H,E vel):V(vel){
        E s=B/3+p;
        g=X*s/(1-2*X*B/3);
        Hs=H/s;
        force=g+4-2*p/s;
        require(force.positive(),"radial sign");
    }
    E regular(E y)const{return (V*(Hs+1)-1)*y+V*force*y*y;}
    E rhs(E y)const{return (1-3*V*y)/g+regular(y);}
    double center()const{
        double y=(1/(3*V)).h*1.12;
        require((1-3*V*y+g*regular(y)).h<0,"radial initial");
        return y;
    }
    double next(double y,E h)const{
        E left=rhs(y);
        double k=left.h;
        for(int i=0;i<8;i++){
            k+=.000001+.02*abs(k);
            E end=y+h*k;
            require(end.positive() && end.h<1000,"radial cap");
            double bound=max(left.h,rhs(end).h);
            if(bound<k)return end.h;
            k=bound;
        }
        throw StepError("radial step");
    }
};
Star start(const Law& L,E rc,E rs,Stats& st){
    E width=ln(rc/rs);
    auto m=full_layer(L,join(rs,rc));st.sound(m.V);
    E B=m.e;
    E xmax=width*2*m.V/(B/3+m.p);
    E tube(0,xmax.h);
    // K=(B-epsilon)/X has inward faces at the extrema of H/(2.5 X').
    E speed0=speed(tube,B,m.p,m.V);
    require(speed0.l>0,"initial speed");
    E K=m.H/(2.5*speed0);
    st.band(tube,B,m.p,m.e,K,0);
    st.Ypeak=st.Y=Radial(tube,B,m.p,m.H,m.V).center();
    E X=width*speed0;
    return {X,K*X};
}
using Jet=array<E,order+1>;
inline E coeff(const Jet&x,const Jet&y,int n){
    E s=x[0]*y[n];
    for(int j=1;j<=n;j++)s=s+x[j]*y[n-j];
    return s;
}
inline E quotient(E A,const Jet&b,const Jet&c,int n){
    for(int j=1;j<=n;j++)A=A-b[j]*c[n-j];
    return A/b[0];
}
struct Series{
    Jet x,w;
    Series(Star y,Material m,int n){
        Jet rho,p,B,H,V,s,F,D;
        x[0]=y.x;w[0]=y.w;
        rho[0]=m.rho;p[0]=m.p;
        for(int i=0;i<n;i++){
            if(i){rho[i]=-rho[i-1]/i;p[i]=-m.g*p[i-1]/i;}
            H[i]=m.a*rho[i]+m.g*p[i]/(m.g-1);
            V[i]=quotient(m.g*p[i],H,V,i);
            B[i]=H[i]-p[i]+w[i];
            s[i]=B[i]/3+p[i];
            F[i]=double(!i)-2*coeff(x,B,i)/3;
            D[i]=quotient(2*coeff(V,F,i),s,D,i);
            x[i+1]=D[i]/(i+1);
            E j=1.5*coeff(w,D,i);
            for(int k=1;k<=i;k++)j=j-x[k]*(H[i-k]-(i-k+1)*w[i-k+1]);
            w[i+1]=(H[i]-j/x[0])/(i+1);
        }
    }
};
Star tube(Star begin,Material t,E dt,Material m){
    // B'=-1.5 w X'/X, hence -9 V/X <= B' <= 0.
    E B=m.e+begin.w;
    E support((B-9*dt*t.V/begin.x).l,B.h);
    E W(0,(begin.w+dt*t.H).h),b=t.e+W;
    if(support.l>0)W=E(max(W.l,(support-t.e).l),min(W.h,(support-t.e).h));
    b=t.e+W;
    E X(begin.x.l,(E(begin.x.h)+dt*2*t.V/(b/3+t.p)).h);
    for(int i=0;i<2;++i){
        b=t.e+W;
        E f=speed(X,b,t.p,t.V);
        require(X.l>0&&f.l>0,"tube");
        E v=t.H-1.5*f*W/X;
        X.h=min(X.h,(begin.x+dt*f).h);
        E next=begin.w+E(0,dt.h)*v;
        W=E(max(W.l,next.l),min(W.h,next.h));
    }
    return {X,W};
}
Star advance(Star y,Material m,Star around,Material t,E dt){
    // Monotonicity of the Euler map gives sharp first-order ranges.
    // Higher terms use the full start box, the last derivative the entire tube.
    auto euler=[&](double X,double W){
        E f=speed(X,m.e+W,m.p,m.V);
        return Star{X+dt*f,W+dt*(m.H-1.5*f*W/X)};
    };
    E f=speed(y.x,m.e+y.w,m.p,m.V);
    require((1-1.5*dt*f/y.x).l>0&&(1-4*dt*m.V*(m.e+y.w)/(m.e+y.w+3*m.p)).l>0,"Euler slope");
    E X(euler(y.x.l,y.w.h).x.l,euler(y.x.h,y.w.l).x.h);
    E W(euler(y.x.l,y.w.l).w.l,euler(y.x.h,y.w.h).w.h);
    Series a(y,m,order-1),b(around,t,order);
    auto tail=[&](const Jet& z,const Jet& remainder){
        E r=remainder[order];
        for(int i=order-1;i>=2;i--)r=z[i]+dt*r;
        return dt*dt*r;
    };
    return {X+tail(a.x,b.x),W+tail(a.w,b.w)};
}
Star layer(const Law&L,int i,E rho,E end,Star y,Stats& st){
    E length=ln(rho/end);
    require(length.l>0,"length");
    E p=L.p(i,rho);
    double time=0;
    double h0=.03125;
    while(true){
        E rem=length-time;
        E h=rem.h<h0?rem:E(h0);
        bool last=rem.h<h0;
        require(last || rem.l>h0,"step overlaps join");
        require(h.l>1.e-12,"step too small");
        try{
            auto m=material(L,i,rho,p);
            E rn=rho*expo(-h),pn=p*expo(-L.g[i]*h);
            auto t=material(L,i,join(rn,rho),join(pn,p));
            Star a=tube(y,t,h,m);
            Stats one;
            one.sound(t.V);
            one.band(a.x,t.e+a.w,t.p,t.e,0,a.w);
            Star b=advance(y,m,a,t,h);
            require(b.x.l>0&&b.w.l>0,"advance");
            st.Y=Radial(a.x,t.e+a.w,t.p,t.H,t.V).next(st.Y,h);
            st.Ypeak=max(st.Ypeak,st.Y);
            st.add(st.background,one.background);
            st.margin=min(st.margin,one.margin);st.vmax=max(st.vmax,one.vmax);
            st.steps++;
            y=b;
            if(last)break;
            time+=h0;
            rho=rn;p=pn;
            h0=min(0.03125,h0*2);
        }catch(const StepError&){
            if(h0<.000005)throw;
            h0*=.5;
        }
    }
    return y;
}
void surface(const Law& L,E rho,Star y,Stats& st){
    E g=L.g[0],k=L.k[0],p=L.p(0,rho),e=L.H(0,rho)-p,B=y.w+e;
    E dh=g*k*powpos(rho,g-1)/(g-1);
    st.sound(g*k*powpos(rho,g-1));
    E b(.995*B.l,B.h),x(y.x.l,1.005*y.x.h);
    require((y.x+6*dh/b).h<x.h&&(B-9*dh/y.x).l>b.l,"tail enclosure");
    E Z=x*b/3/(1-2*x*b/3);
    require(Z.l>0,"tail horizon");
    E pp(0,p.h),u=pp/b;
    E N=5*pp+Z*square(b+pp)/b,P=5*pp/N;
    require(P.h<.0005,"tail location");
    E A=(Z*(1+u)+5*u/(1+u))/(1+exactE(6,5)*P);
    st.add(st.background,A);st.test(A-.125,"tail A small");st.test(.5625-A,"tail A large");
    for(int i:{7,9}){
        E kappa=exactE(i,12);
        // q / R^i = (epsilon/rho) rho^(1-i*Gamma/12) (N/(5 k))^(i/12) / B.
        assert(i==7 ? (1-kappa*g).l>0 : (1-kappa*g).h<0);
        E ratio=(1+E(0,(k*powpos(rho,g-1)/(g-1)).h))/b*powpos(N/(5*k),kappa)*powpos(rho,1-kappa*g);
        if(i==7)st.test(3.5-ratio,"tail high");
        else st.test(ratio-1.-9*powpos(E(P.h),exactE(1,3)),"tail low");
    }
    Radial fin(x,b,pp,E(0,L.H(0,rho).h),E(0,(g*k*powpos(rho,g-1)).h));
    require(st.Y<1000&&fin.rhs(1000).h<0,"radial tail");
    x.h=(y.x+6*dh/b).h;b.l=(B-9*dh/y.x).l;
    E c=x*b/3;
    E cc=square(E(29979245800.)),G=E(66743.)/1.e12,solar=E(198841)*1.e14*1.e14;
    E pi(3.14159265358979,3.14159265358980);
    E m2=c*c*x*cc/(4*pi*G*1.e15)*square(cc/(G*solar));
    st.masses=enclosed::root(m2);st.compact=c;
}
Stats slab(const Law& L,E rc){
    Stats s;E cut(1.e-11);
    E rs(rc.l*.995);
    assert(rs.positive() && rs.h<rc.l);
    int top=L.find(rs);
    Star y=start(L,rc,rs,s);
    for(int i=top;i>=0;--i){
        E end=i?L.r[i]:cut;
        y=layer(L,i,rs,end,y,s);
        rs=end;
    }
    surface(L,cut,y,s);s.cells=1;
    return s;
}
Stats sweep(const Law& L,E range,int depth=0){
    try{
        return slab(L,range);
    }catch(const StepError& e){
        if(depth>16||range.width()<1e-8){
            cerr<<L.name<<" unresolved at "<<range<<" depth "<<depth<<" "<<e.what()<<endl;
            throw;
        }
    }
    auto s=sweep(L,E(range.l,range.mid()),depth+1);
    s.merge(sweep(L,E(range.mid(),range.h),depth+1));
    return s;
}
void prove(const string& name,int low,int high){
    Law L(name);
    E l=exactE(low,1000),h=exactE(high,1000);
    E left=slab(L,l).masses,right=slab(L,h).masses;
    cout<<name<<" endpoint masses "<<left<<" "<<right<<flush;
    assert(left.h<exactE(6,5).l&&right.l>exactE(8,5).h);
    auto s=sweep(L,E(l.l,h.h));
    cout<<" cells "<<s.cells<<" steps "<<s.steps<<" A "<<s.background
        <<" C "<<s.compact<<" sound speed squared <= "<<s.vmax
        <<" radial ratio through cutoff <= "<<s.Ypeak<<endl;
}
int main(){
    assert(fegetround()==FE_TONEAREST);
    volatile double a=numeric_limits<double>::denorm_min();
    assert(a>0 && up(0.)==a && a+a>a && down(0.)==-a);
    cout<<setprecision(10);
    for(auto [name,l,h]:vector<tuple<string,int,int>>{
        {"SLy",765,1060},{"APR4",815,1045},{"ENG",690,910},{"H4",485,730},
        {"MPA1",612,750},{"MS1",386,479},{"ALF2",564,822},{"WFF1",976,1240}}){
        prove(name,l,h);
    }
    cout<<"PASS. Eight continuous sequences span 1.2 to 1.6 solar masses."<<endl;
}
