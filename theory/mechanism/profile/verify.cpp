#include "tensor.hpp"
using namespace tensor;
#include "surface_band.hpp"
using Fields=array<P,5>;
constexpr double Y0=1./8192;
static Checks check;
struct Box {
    double l,h;
    Fields state,dy,dA,dX;
    Box(double a,double b):l(a),h(b){}
    P Y()const{return .5*(l+h)+.5*(h-l)*var(0);}
    P A()const{return (11+7*var(1))*rat(1,32);}
    void derivatives(){
        for(int i=0;i<5;i++){
            dy[i]=derivative(state[i],0)*P(E(2)/E(h-l));
            dA[i]=derivative(state[i],1)*rat(32,7);
            dX[i]=derivative(state[i],2)*2;
        }
    }
};
// Endpoints q = (m/n) (1-y)^k. These are the only density laws the
// verifier needs to evaluate, because the unscaled equations are affine in q.
struct Control {int k;P m,n;};
static Control ctrl(int region,int side,P y){
    if(oneSided && !side)return {0,1,1};
    if(region==0){
        if(!side)return {2,3-2*y,3};
        return {4,1+34*y,1+40*y};
    }
    if(!side)return {7,7,2};
    return {9,1+9*power(1-y,4),1};
}
struct Field {
    P Y,A,t0,t1,t2,v0,v1,v2,l0,l1,lv,lvv,qc,E0;
    Field(const Box& box,int region,int side){
        P y=box.Y(),a=box.A(),r=1-y,R=power(r,12),W=1-R;
        P base=5+6*R,U=a*base*rat(1,5),l=R*U*rat(1,5),cc=1+2*l;
        P g=U*W*cc,Z=U*W*(1-l);E0=1+2*Z;
        auto [k,m,n]=ctrl(region,side,y);
        check.require(m,"q numerator");
        check.require(1-l,"1-alpha");
        P rK=power(r,k),q=m*rK,b=power(r,12-k);
        P G=(3*q-n)*E0,H=W*cc*(5*m*(1-l)+U*n*b)-3*b*(n-q);
        P F=b*G+(1-2*l)*H;
        check.require(F,"outward coordinate");
        P pow=power(r,11-k),scale=pow*base;
        Y=base*cc*W*F*rat(1,12);
        A=pow*cc*a*(base*(W*G-(1+rat(1,5)*U*(1-2*R))*rK*H)+6*W*F*rK);
        P ac=3*(q*(1-l)+n*l),dc=3*(n-q)*(1-l);
        P N=n*cc;
        t0=scale*(2*N*E0);
        t1=scale*(-3*N+2*dc+(2*N+ac)*g);
        t2=scale*(-2*N);
        v0=scale*N*g;
        v1=scale*(5*N-dc-2*g*N);
        v2=scale*(-4*ac);
        l0=scale*6*g*N;
        l1=scale*(6*N-dc+(ac-2*N)*g);
        lv=scale*(-8*ac);
        lvv=scale*(24*ac);
        qc=g;
    }
    P tide(const P& t)const{return t0+t*(t1+t2*t);}
    P drag(const P& v)const{return v0+v*(v1+v2*v);}
    P rateL(const P& t,const P& v,const P& L)const{
        P Z=(1+qc)*E0+t*qc*qc;
        return E0*(l1+t2*t+lv*v)*L+lvv*v*v*(Z+.5*t*E0)+l0*(Z-.5*t*E0);
    }
    P chord(const P& t,const P& width)const{
        return lvv*((1+qc)*E0+t*(qc*qc+.5*E0))*(.25*width*width);
    }
};
static void center_region(const Fields& start){
    Box b(0,Y0);
    P tc=.5,vc=rat(5,12)+rat(11,30)*b.A(),hc=7.5*vc;
    P dt=rat(37,10000),dv=rat(28,10000),dl=rat(25,1000);
    check.require(tc-dt-start[0].edge(2,-1),"entry T low");
    check.require(start[0].edge(2,1)-tc-dt,"entry T high");
    check.require(vc-dv-start[1],"entry V low");
    check.require(start[2]-vc-dv,"entry V high");
    check.require(hc-dl-start[3],"entry L low");
    check.require(start[4]-hc-dl,"entry L high");
    for(int k=0;k<2;k++){
        Field f(b,0,k);
        for(int sign:{-1,1}){
            check.require((-sign)*f.tide(tc+sign*dt),"central tide");
            check.require((-sign)*(f.drag(vc+sign*dv)-rat(11,30)*f.A),"central drag");
            for(int j:{-1,1}){
                P t=tc+j*dt;
                for(int l:{-1,1}){
                    P val=f.rateL(t,vc+l*dv,hc+sign*dl)-2.75*f.A*f.E0;
                    if(sign<0)val=val-f.chord(t,2*dv);
                    check.require((-sign)*val,"central quadrupole");
                }
            }
        }
    }
}
static void slab(const Box& box,int region){
    const auto& [t,vl,vu,ll,lu]=box.state;
    const auto &dx=box.dX;
    check.require(dx[0],"tide slope");
    check.require(t,"tide positive");
    check.require(vl,"drag positive");
    check.require(vu-vl,"drag order");
    // The L rate is affine in L. Each L inequality holds independently
    // of the other endpoint. At any reached state both inequalities hold.
    if(!oneSided)check.require(lu-ll,"source order");
    for(int k=0;k<2;k++){
        Field f(box,region,k);
        auto transport=[&](int i){return box.dy[i]*f.Y+box.dA[i]*f.A;};
        P drift=f.tide(t)-transport(0);
        check.require(drift.edge(2,-1),"tide low");
        check.require(-drift.edge(2,1),"tide high");
        check.require((f.drag(vl)-transport(1))*dx[0]-drift*dx[1],"drag low");
        check.require((transport(2)-f.drag(vu))*dx[0]+drift*dx[2],"drag high");
        P dlo=(transport(3)*dx[0]+drift*dx[3])*f.E0;
        P dup=(transport(4)*dx[0]+drift*dx[4])*f.E0;
        P cost=f.chord(t,vu-vl);
        for(const auto& v:{vl,vu}){
            check.require((f.rateL(t,v,ll)-cost)*dx[0]-dlo,"source low");
            check.require(dup-f.rateL(t,v,lu)*dx[0],"source high");
        }
    }
}
static pair<Box,Fields> read_box(istream& f,int ny,int na,int nx,int number,int& prev,vector<Small>& old){
    int a,b;
    if(!(f>>a>>b))throw runtime_error("missing panel");
    assert(a==prev&&b>a&&b<=(1<<20));prev=b;
    Box q(ldexp(a,-20),ldexp(b,-20));
    int n=5*(na+1)*(nx+1);
    vector<Small> c(n*(ny+1));
    for(auto& u:c)if(!(f>>u)||u<-(1LL<<57)||u>(1LL<<57))throw runtime_error("data");
    if(number)assert(equal(old.begin(),old.end(),c.begin()));
    old.assign(c.begin()+n,c.begin()+2*n);
    Fields first;
    for(int i=0;i<5;i++){
        auto at=[&](int j,int k,int l){return Wide(c[j*n+(i*(na+1)+k)*(nx+1)+l]);};
        for(int k=0;k<=na;k++)for(int l=0;l<=nx;l++)buf.put(pack(0,k,l),at(0,k,l));
        first[i]=buf.finish(-52,0.,false);
        for(int k=0;k<=na;k++)for(int l=0;l<=nx;l++){
            buf.put(pack(0,k,l),at(0,k,l)+at(1,k,l));
            buf.put(pack(1,k,l),at(1,k,l)-at(0,k,l));
            for(int j=2;j<=ny;j++){
                buf.put(pack(j,k,l),2*at(j,k,l));
                buf.put(pack(j%2,k,l),-2*at(j,k,l));
            }
        }
        q.state[i]=buf.finish(-53,0.,false);
        assert(q.state[i].r==0);
    }
    q.derivatives();
    return {q,first};
}
int main(){
    assert(fegetround()==FE_TONEAREST);
    volatile double a=numeric_limits<double>::denorm_min();
    assert(a>0 && up(0.)==a && a+a>a && down(0.)==-a);
    int ny,na,nx,n;
    if(!(cin>>ny>>na>>nx>>n))return 2;
    assert(2<=ny&&ny<=12&&1<=na&&na<=12&&1<=nx&&nx<=(oneSided?24:16)&&0<n&&n<=2000);
    cout<<"Profile control: "<<(oneSided?"one-sided":"two-sided")<<endl;
    int prev=128;
    vector<Small> old;
    int limits[]={0,262144,1048576};
    for(int j=0;j<n;j++){
        auto [p,start]=read_box(cin,ny,na,nx,j,prev,old);
        int sg=int(lower_bound(limits+1,limits+3,prev)-limits-1);
        assert(p.l>=ldexp(limits[sg],-20)&&p.h<=ldexp(limits[sg+1],-20));
        if(j==0)center_region(start);
        slab(p,sg);
    }
    assert(prev==(1<<20));cin>>ws;assert(cin.eof());
    cout<<"Interior pass. Panels "<<n<<", signs "<<check.passed
        <<", nodes "<<check.nodes<<", maximum depth "<<check.depth<<endl;
    finalmap::Checker(na,nx,old).finish();
}
