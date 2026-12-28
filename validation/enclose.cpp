// Outward-rounded profile test for a *specified* polygonal law.
// The binary64 knots and central pressure are the exact input data.
// Time within a step is t in [0,1], with p=p0-h*t, e=e0-k*t.
#include "../theory/include/interval.hpp"

namespace certified {
#ifdef REFINE
constexpr int N=6;
#else
constexpr int N=5;
#endif
struct NeedSplit {};
struct Stop {string why;};
struct Material {E p,e;};
struct Flow {E X,W;}; // X = 4 pi r², W = mean energy density - e
struct Check {
    int sense=1; // +1 every inequality proved, 0 unknown, -1 strict violation
    string cause="all";
    E pressure;
    void test(E g,const string& name,E p,bool both=true){
        if(g.h<0 && both){
            sense=-1;cause=name;pressure=p;
        }else if(g.l<=0 && sense>0){
            sense=0;cause=name;pressure=p;
        }
    }
};
E intersect(E a,E b){
    if(a.h<b.l || b.h<a.l)throw Stop{"inconsistent_enclosure"};
    return {max(a.l,b.l),min(a.h,b.h)};
}
E root12(E p){
    auto power=[](E a){E a3=a*a*a;return square(square(a3));};
    p=intersect(p,E(0,1));
    double l=p.l>0?pow(p.l,1./12)*(1.-1.e-12):0;
    double h=p.h>0?pow(p.h,1./12)*(1.+1.e-12):0;
    if((l>0 && power(l).h>p.l)||(h>0 && power(h).l<p.h))
        throw Stop{"bad_twelfth_root"};
    if(!(l>=0 && h>=l && (h>0 || p.h==0)))throw Stop{"invalid_twelfth_root"};
    return intersect(E(l,h),E(0,1));
}
Check band(E X,Material a,E B,E wOverX){
    Check c;
    E p=a.p,e=a.e,z=X*B/3,f=1-2*z;
    if(!f.positive() || !B.positive())throw NeedSplit{};
    E u=p/B,Z=z/f,T=1+u;
    E P=5*u/(5*u+Z*square(T)),w=root12(P),y=1-w;
    E A=(Z*T+5*u/T)/(1+exactE(6,5)*P);
    c.test(A-.125,"A_low",p);
    c.test(.5625-A,"A_high",p);
    E w2=square(w),w4=square(w2);
    if(w.h>=.75){
        // Evaluate the vanishing central gap after dividing by 1-w.
        E gap;
        if(w.l>.9){
            E sum=1;
            for(int j=1;j<12;j++)sum=1+w*sum;
            E coef=B*square(T)/(15*u*f);
            E L=wOverX*sum/(B*coef*P);
            gap=1+w+w2+w*w2+6*w4/(1+40*y)-L;
        }else gap=e/B-w4*(1+34*y)/(1+40*y);
        c.test(gap,"inner_floor",p,w.l>.75);
    }
    if(w.l<=.75)
        c.test(e/B-w*square(w4)*(1+9*w4),"outer_floor",p,w.h<.75);
    return c;
}
E rate(E X,E B,E p,E H,E h){
    return 2*h*(1-2*X*B/3)/(H*(B/3+p));
}
struct Jet {
    using Series=array<E,N+1>;
    Series X,W;
    static E coeff(const Series& a,const Series& b,int j){
        E v=a[0]*b[j];
        for(int i=1;i<=j;i++)v=v+a[i]*b[j-i];
        return v;
    }
    Jet(Flow y,Material m,E h,E k,int order){
        Series B,H,S,L,V;
        X[0]=y.X;W[0]=y.W;
        H[0]=m.e+m.p;H[1]=-h-k;
        for(int j=0;j<order;j++){
            B[j]=W[j]+(j==0?m.e:j==1?-k:E(0));
            S[j]=B[j]/3+(j==0?m.p:j==1?-h:E(0));
            L[j]=coeff(H,S,j);
            E v=2*h*(E(j==0?1:0)-2*coeff(X,B,j)/3);
            for(int i=1;i<=j;i++)v=v-L[i]*V[j-i];
            V[j]=v/L[0]; X[j+1]=V[j]/(j+1);
            E b=k*X[j]-1.5*coeff(W,V,j);
            for(int i=1;i<=j;i++)b=b-X[i]*(j+1-i)*W[j+1-i];
            W[j+1]=b/((j+1)*X[0]);
        }
    }
};
// B is nonincreasing and e<=B. W'=k-1.5 W X'/X, hence W'<=k.
// The bounds below are a priori on the entire step, with two intersections.
Flow tube(Flow y,Material a,Material all,E h,E k){
    E H=all.p+all.e,B0=a.e+y.W;
    E B(max(all.e.l,(B0-9*h/(H*y.X)).l),B0.h);
    E W=intersect(E(0,(y.W+k).h),B-all.e);
    E X(y.X.l,(y.X+2*h/(H*(B/3+all.p))).h);
    for(int j=0;j<2;j++){
        B=intersect(B,all.e+W);
        E v=rate(X,B,all.p,H,h);
        if(!v.positive())throw NeedSplit{};
        X=intersect(X,y.X+E(0,1)*v);
        W=intersect(W,y.W+E(0,1)*(k-1.5*W*v/X));
    }
    return {X,W};
}
Flow advance(Flow y,Material a,Material all,Flow t,E h,E k){
    E H=a.p+a.e;
    E v=rate(y.X,a.e+y.W,a.p,H,h);
    if(!(1-1.5*v/y.X).positive() || !(1-4*h/H).positive())throw NeedSplit{};
    auto first=[&](E X,E W){
        E f=rate(X,a.e+W,a.p,H,h);
        return Flow{X+f,W+k-1.5*W*f/X};
    };
    E X(first(y.X.l,y.W.h).X.l,first(y.X.h,y.W.l).X.h);
    E W(first(y.X.l,y.W.l).W.l,first(y.X.h,y.W.h).W.h);
    Jet low(y,a,h,k,N-1),high(t,all,h,k,N);
    for(int j=2;j<N;j++){X=X+low.X[j];W=W+low.W[j];}
    return {intersect(X+high.X[N],t.X),intersect(W+high.W[N],t.W)};
}
struct Proof {
    Check result;
    int steps=0;
    int cap;
    double maxFrac;
    Proof(int level):cap(level),maxFrac(.14/level){}
    void record(Check c){
        if(c.sense<result.sense)result=c;
        if(++steps>250000)throw Stop{"work_limit"};
    }
    // A single affine law on this segment. The two endpoints are exact binary64
    // values except the central energy, which is an interval interpolation.
    void piece(Flow& y,Material a,Material b,E h,E k,int depth){
        if(result.sense<0)return;
        if(depth>56)throw Stop{"depth_limit"};
        Material all{join(a.p,b.p),join(a.e,b.e)};
        try{
            E v=rate(y.X,y.W+a.e,a.p,a.p+a.e,h);
            if(v.h>maxFrac*y.X.l || (h+k).h>maxFrac*(b.p+b.e).l)throw NeedSplit{};
            Flow t=tube(y,a,all,h,k);
            E B=intersect(t.W+all.e,E(all.e.l,(a.e+y.W).h));
            Check c=band(t.X,all,B,t.W/t.X);
            if(c.sense==0 && depth<22){
                auto point=band(y.X,a,y.W+a.e,y.W/y.X);
                if(point.sense<0)c=point;
                else if(point.sense>0 &&
                  (v.h>1e-9*y.X.l || (h+k).h>1e-9*(b.p+b.e).l))throw NeedSplit{};
                else if(point.sense==0 && depth<5)throw NeedSplit{};
            }
            if(c.sense>=0)y=advance(y,a,all,t,h,k);
            record(c);
            return;
        }catch(const NeedSplit&){}
        Material mid{(a.p+b.p)*.5,(a.e+b.e)*.5};
        piece(y,a,mid,h*.5,k*.5,depth+1);
        piece(y,mid,b,h*.5,k*.5,depth+1);
    }
    void run(const vector<double>& p,const vector<double>& e,double pc){
        if(!(pc>0 && pc<=p.back() && p.front()==0 && e.front()>0))throw Stop{"range"};
        int j=int(lower_bound(p.begin(),p.end(),pc)-p.begin());
        for(int i=1;i<=j;i++)
            if(!(e[i]>e[i-1] && p[i]>p[i-1]))throw Stop{"not_increasing"};
        E slope=(E(e[j])-e[j-1])/(E(p[j])-p[j-1]);
        Material a{pc,E(e[j-1])+slope*(E(pc)-p[j-1])};
        // Initial enthalpy and density spans are small. K=W/X is trapped
        // between the extrema of k/(2.5 X') by its exact linear equation.
        E initial=E(pc)-p[j-1];
        double d=.03125;
        while((initial*d*(1+slope)).h>1e-6*(a.e+a.p).l/cap)d*=.5;
        if(!(d>0))throw Stop{"tiny_initial"};
        E h=initial*d,k=slope*h;
        Material b{a.p-h,a.e-k};
        Material all{join(a.p,b.p),join(a.e,b.e)};
        E B=all.e,H=all.e+all.p;
        E X(0,(2*h/(H*(B/3+all.p))).h);
        E v=rate(X,B,all.p,H,h);
        if(!v.positive())throw Stop{"initial_metric"};
        E K=k/(2.5*v);
        record(band(X,all,B,K));
        Flow y{v,K*v};
        a=b;
        for(;j>0 && result.sense>=0;j--){
            b={p[j-1],e[j-1]};
            piece(y,a,b,a.p-b.p,a.e-b.e,0);
            a=b;
        }
    }
};
}
int main(int argc,char** argv){
    using namespace certified;
    assert(fegetround()==FE_TONEAREST);
    volatile double a=numeric_limits<double>::denorm_min();
    assert(a>0 && up(0.)==a && a+a>a && down(0.)==-a);
    ios::sync_with_stdio(false);cin.tie(nullptr);cout<<setprecision(17);
    int n,m;int level=argc==2?stoi(argv[1]):1;
    if(level<1||level>16)return 2;
    while(cin>>n>>m){
        vector<double> p(n),e(n);
        for(int i=0;i<n;i++)if(!(cin>>p[i]>>e[i]))return 2;
        for(int i=0;i<m;i++){
            double pc;if(!(cin>>pc))return 2;
            Proof proof(level);
            try{
                proof.run(p,e,pc);
                const auto& r=proof.result;
                cout<<(r.sense>0?"inside":r.sense<0?"outside":"unresolved")<<" "
                    <<r.cause<<" "<<r.pressure.l<<" "<<r.pressure.h<<" "<<proof.steps<<"\n";
            }catch(const Stop& s){cout<<"unresolved "<<s.why<<" 0 0 "<<proof.steps<<"\n";}
            catch(const NeedSplit&){cout<<"unresolved start 0 0 "<<proof.steps<<"\n";}
            catch(const std::exception&){cout<<"unresolved arithmetic 0 0 "<<proof.steps<<"\n";}
        }
    }
    return cin.eof()?0:3;
}
