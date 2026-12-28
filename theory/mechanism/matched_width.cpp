// Same dimensionless tide, disjoint one-percent Q requirements.
// Both members are self-bound. Test both a continuous interior
// with changes in sound speed (R) and one with a density jump (J).
#include "observables.hpp"
struct Data {E L,Q,m;};
static Data solve(bool jump,bool high,I central,bool companion=false){
    // p and e are in the common units of this EOS, before normalizing the inner intercept.
    array<I,26> p{},e{},k{};
    e[0]=1;
    int n=1;
    if(!high){
        k[0]=1;p[1]=central;e[1]=1+central;
    }else if(jump){
        n=3;
        k[0]=exact(25,9);k[1]=exact(25,17);k[2]=1;
        p[1]=exact(4,25);p[2]=exact(17,50);p[3]=central;
        e[1]=exact(323,100);
        for(int j=1;j<3;j++)e[j+1]=e[j]+k[j]*(p[j+1]-p[j]);
    }else{
        n=24;
        for(int j=0;j<n;j++){
            k[j]=exact(1000,17*(j+4)); p[j+1]=exact(2*(j+1),25);
            e[j+1]=e[j]+k[j]*(p[j+1]-p[j]);
        }
        if(companion){k[n]=1;p[n+1]=central;e[n+1]=e[n]+central-p[n];n++;}
    }
    I scale=e[n]-k[n-1]*p[n];
    assert(scale.positive());
    for(int j=0;j<=n;j++){if(j)p[j]=p[j]/scale;e[j]=e[j]/scale;}
    I pc=p[n],cur;
    kappa=k[n-1].mid();X0=high&&!companion?1./256.:1./32.;
    auto y=center(pc,cur,false,k[n-1]);
    assert((cur-p[n-1]).positive() && (pc-cur).positive());
    Moments ints;
    ints.zmax=(X0*e[n]/3).box().h;
    ints.add(E(0,X0),(k[n-1]*(pc-cur)).box());
    assert(((e[n-1]+k[n-1]*(cur-p[n-1]))/e[n]).box().l>.8);
    bool excluded=false;
    for(int j=n-1;j>=0;j--){
        assert(y[4].positive());
        Layer layer{p[j],e[j],k[j],cur-p[j]};
        if(companion)layer.advance(y,order,tol);
        else {
            auto visit=[&](const Layer& a,double clock,double d,const Curve& poly,const State& err){
                ints.visit(a,clock,d,poly,err);
            };
            layer.observed(y,order,tol,visit);
        }
        cur=p[j];
        I ed=e[j];
        if(high && jump && j==1){
            auto xj=y[0],zj=y[1];
            I g=(zj+xj*cur)/(1-2*zj);
            ed=e[0]+k[0]*cur;
            assert(g.positive() && y[4].positive() && (e[j]-ed).positive());
            y[2]=y[2]-xj*(e[j]-ed)/(zj+xj*cur);
            y[4]=y[4]+(1/(ed+cur)-1/(e[j]+cur))/g;
            assert(y[4].positive());
            if(!companion)ints.add(xj.box(),(e[j]-ed).box());
        }
        if(!companion && j>0 && high){
            E z=y[1].box(),q=(y[0]*ed/(3*y[1])).box(),u=(y[0]*cur/(3*y[1])).box();
            E Z=z/(1-2*z);
            E w=powpos(1/(1+Z*square(1+u)/(5*u)),exactE(1,12));
            E lo=square(square(w))*(1+34*(1-w))/(1+40*(1-w));
            if(w.l>.75 && q.h<lo.l){
                if(!excluded)cout<<"Lower density condition fails at j="<<j<<" w="<<w<<" q="<<q<<" floor="<<lo<<endl;
                excluded=true;
            }
        }
    }
    auto [x,z,yi,h,w,B]=y;
    assert(w.positive());
    E m=z.box()*root((x/scale).box());
    cout<<(high?(jump?"Jump":"24 segments"):"Single slope")<<" C "<<z<<" mass units "<<m<<" radial "<<w<<endl;
    if(companion)return {0.,0.,m};
    if(high)assert(excluded);
    ints.add(x.box(),e[0].box());
    E den=3*root(x.box())*z.box();
    E eta4=ln(ints.m[1]*den/square(ints.m[0]));
    E eta6=ln(ints.m[2]*square(den)/(ints.m[0]*square(ints.m[0])));
    I Y=yi-x*e[0]/z;
    I J=h/((6+2*h)*z*z*z),L=deform(z,Y),Q=spinQ(z,Y,h,B);
    cout<<"  eta4 "<<eta4<<" eta6 "<<eta6<<" min i_N > "<<ints.imin<<" Cmax <= "<<ints.zmax<<endl;
    cout<<"  Lambda "<<L<<" I "<<J<<" Q "<<Q<<endl;
    assert(ints.imin>exactE(265,1000).h && ints.zmax<exactE(3,10).l);
    assert(eta4.h<exactE(15,100).l && eta6.h<exactE(35,100).l);
    assert(eta4.positive() && eta6.positive());
    assert(L.box().l>50 && L.box().h<5000 && J.positive() && Q.positive());
    return {L.box(),Q.box(),m};
}
int main(int argc,char**argv){
    assert(fegetround()==FE_TONEAREST);
    volatile double a=numeric_limits<double>::denorm_min();
    assert(a>0 && up(0.)==a && a+a>a && down(0.)==-a);
    order=argc>1?stoi(argv[1]):16;
    assert(order==16||order==12);
    tol=order==16?1e-16:1e-14;
    cout<<setprecision(13)<<"Taylor order "<<order<<endl;
    for(bool jump:{false,true}){
        auto h=solve(jump,true,jump?exact(73,100):exact(48,25));
        I l=exact(jump?23736852:25307981,100000000);
        I r=exact(jump?23736854:25307982,100000000);
        auto left=solve(jump,false,l); auto right=solve(jump,false,r);
        assert(left.L.l>h.L.h && right.L.h<h.L.l);
        auto low=solve(jump,false,I(join(l.box(),r.box())));
        E err=(h.Q-low.Q)/(h.Q+low.Q);
        cout<<"Unavoidable relative error "<<err<<endl;
        assert(err.l>exactE(jump?100:110,10000).h);
        auto h2=solve(jump,true,jump?4:8,true),l2=solve(jump,false,jump?exact(7,5):exact(1,2),true);
        E ref=exactE(jump?7:8,5);
        E Mh=ref*h2.m/h.m,Ml=ref*l2.m/low.m;
        cout<<"Companion masses at "<<ref<<" solar reference "<<Mh<<" "<<Ml<<endl;
        assert(Mh.l>2 && Ml.l>2);
    }
    cout<<"PASS"<<endl;
}
