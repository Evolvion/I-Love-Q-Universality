// Integer replay of the full one-sided interior certificate.
// Build with gmpxx and gmp. Input is the decompressed one_sided.txt.gz.
#include "whole.hpp"
using namespace exact;
using State=array<P,5>;
const P A=(11+7*axis(1))*P(1,32);

struct Rates{
    P Y,B,s,E,a,d,g;
    Rates(const P& y,int k){
        P w=1-y,R=pow(w,12),W=1-R,b=5+6*R,U=A*b*P(1,5);
        P alpha=R*U*P(1,5),c=1+2*alpha;
        E=1+2*U*W*(1-alpha); g=U*W*c;
        P m=k==9?1+9*pow(w,4):(k==4?1+34*y:P(1));
        P n=k==4?1+40*y:P(1);
        P Q=m*pow(w,k),p=pow(w,12-k),u=pow(w,11-k);
        P G=(3*Q-n)*E,H=3*(n-Q)*p-W*c*(5*m*(1-alpha)+n*U*p);
        P F=p*G+(2*alpha-1)*H;
        total.prove(m,"density numerator");
        total.prove(1-alpha,"pressure denominator");
        total.prove(F,"outward progress");
        Y=W*F*c*b*P(1,12);
        B=A*c*(W*(5+12*R)*u*G+pow(w,11)*(b*(1+U*(1-2*R)*P(1,5))+6*W*(2*alpha-1))*H);
        s=n*u*c*b;
        a=3*u*b*(Q*(1-alpha)+n*alpha);
        d=3*u*b*(n-Q)*(1-alpha);
    }
    P tide(const P& t)const{
        return 2*s*E+(s*(2*g-3-2*t)+2*d+a*g)*t;
    }
    P drag(const P& v)const{
        return s*g+((5-2*g)*s-d-4*a*v)*v;
    }
    // This rate has one extra factor E. On the lower face use the
    // tangent in v at the midpoint. The chord bounds the upper face.
    P spin(const P& t,const P& v,const P& L,const P& loss)const{
        P h=(1+g)*E+t*g*g;
        return E*((6-2*(g+t))*s-d+a*(g-8*v))*L
              +6*(a*(4*v*v-loss)*(h+E*t*P(1,2))+s*g*(h-E*t*P(1,2)));
    }
};

void centre(const State& f){
    const P y=(1+axis(0))*P(1,16384),t(1,2),v=P(5,12)+A*P(11,30),L=P(15,2)*v;
    const P dt(37,10000),dv(28,10000),dl(25,1000);
    for(int u:{-1,1}){
        total.prove(u*(edge(edge(f[0],0,-1),2,u)-t)-dt,"tide entry");
        total.prove(u*(edge(f[u<0?1:2],0,-1)-v)-dv,"drag entry");
        total.prove(u*(edge(f[u<0?3:4],0,-1)-L)-dl,"spin entry");
    }
    for(int k:{0,4}){
        Rates r(y,k);
        for(int u:{-1,1}){
            total.prove(-u*r.tide(t+u*dt),"central tide");
            total.prove(-u*(r.drag(v+u*dv)-P(11,30)*r.B),"central drag");
            for(int j:{-1,1})for(int l:{-1,1}){
                P loss=u<0?4*dv*dv:P(0);
                P value=r.spin(t+j*dt,v+l*dv,L+u*dl,loss)-P(11,4)*r.B*r.E;
                total.prove(-u*value,"central spin");
            }
        }
    }
}

void panel(const State& f,int lo,int hi){
    State x,y,a;
    for(int j=0;j<5;j++){
        x[j]=2*diff(f[j],2);
        y[j]=P(2097152,hi-lo)*diff(f[j],0);
        a[j]=P(32,7)*diff(f[j],1);
    }
    const auto& t=f[0];
    total.prove(x[0],"tide coordinate");
    total.prove(t,"positive tide");
    total.prove(f[1],"positive drag");
    total.prove(f[2]-f[1],"drag interval");
    const P pos=(lo+hi+(hi-lo)*axis(0))*P(1,2097152);
    for(int k:{0,hi<=262144?4:9}){
        Rates r(pos,k);
        auto drift=[&](int i){return r.Y*y[i]+r.B*a[i];};
        P D=r.tide(t)-drift(0);
        for(int u:{-1,1}){
            total.prove(-u*edge(D,2,u),"tide face");
            int j=u<0?1:2;
            total.prove(-u*((r.drag(f[j])-drift(j))*x[0]-x[j]*D),"drag face");
            j+=2;
            P loss=u<0?pow(f[2]-f[1],2):P(0);
            P carry=r.E*(x[0]*drift(j)+x[j]*D);
            for(int h:{1,2})
                total.prove(-u*(x[0]*r.spin(t,f[h],f[j],loss)-carry),"spin face");
        }
    }
}

int main(){
    int ny,na,nx,n;
    check(bool(cin>>ny>>na>>nx>>n)&&ny==8&&na==8&&nx==20&&n==96,"shape");
    int last=128;
    const int size=5*(na+1)*(nx+1);
    vector<Z> c(size*(ny+1)),prev;
    for(int r=0;r<n;r++){
        int i,j;
        check(bool(cin>>i>>j)&&last==i&&i<j&&j<=1048576,"mesh");
        check(i>=262144||j<=262144,"density seam");last=j;
        for(auto& z:c)check(bool(cin>>z),"coefficient");
        if(r)check(equal(prev.begin(),prev.end(),c.begin()),"face mismatch");
        prev.assign(c.begin()+size,c.begin()+2*size);
        State fields;
        for(int b=0;b<5;b++){
            for(int h=0;h<=na;h++)for(int l=0;l<=nx;l++){
                int key=64*h+4096*l;
                const Z* row=c.data()+((b*(na+1)+h)*(nx+1)+l);
                tmp.add(key,(row[0]+row[size])<<27);
                tmp.add(key+1,(row[size]-row[0])<<27);
                for(int v=2;v<=ny;v++){
                    tmp.add(key+v,row[v*size]<<28);
                    tmp.add(key+v%2,-(row[v*size]<<28));
                }
            }
            fields[b]=tmp.take();
        }
        if(!r)centre(fields);
        panel(fields,i,j);
        if((r+1)%12==0)cout<<"covered "<<r+1<<" of "<<n<<endl;
    }
    string extra;
    check(last==1048576&&!(cin>>extra)&&cin.eof(),"file end");
    check(total.signs==2532,"sign count");
    cout<<"PASS. Integer interior, "<<total.signs<<" signs, "<<total.nodes
        <<" nodes, depth "<<total.depth<<endl;
}
