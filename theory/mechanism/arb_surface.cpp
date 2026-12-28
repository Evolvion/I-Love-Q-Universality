// Separate surface proof for the one-sided class. No tensor, affine form,
// split-log formula or exterior series truncation from the first verifier.
#include "transition/ball.hpp"
#include <map>
#include <tuple>

namespace {
B scale(int a,int b){return B(a)/b;}
B logb(B a){ B r;arb_log(r.v,a.v,prec);return r; }
B symmax(B a,B b){return mag(hull(a,b));}

// Two coordinate directions and the unmixed second derivatives.
struct J{
    B v;
    array<B,2> d,dd;
    J()=default;
    J(int a):v(a){}
    J(B a):v(a){}
    static J var(B value,int k){J z(value);z.d[k]=1;return z;}
    friend J operator+(J a,const J& b){
        a.v=a.v+b.v;
        for(int i:{0,1}){a.d[i]=a.d[i]+b.d[i];a.dd[i]=a.dd[i]+b.dd[i];}
        return a;
    }
    friend J operator-(J a,const J& b){
        a.v=a.v-b.v;
        for(int i:{0,1}){a.d[i]=a.d[i]-b.d[i];a.dd[i]=a.dd[i]-b.dd[i];}
        return a;
    }
    friend J operator*(const J&a,const J&b){
        J z(a.v*b.v);
        for(int i:{0,1}){
            z.d[i]=a.d[i]*b.v+a.v*b.d[i];
            z.dd[i]=a.dd[i]*b.v+2*a.d[i]*b.d[i]+a.v*b.dd[i];
        }
        return z;
    }
    friend J operator/(const J&a,const J&b){
        J z(a.v/b.v);
        for(int i:{0,1}){
            z.d[i]=(a.d[i]-z.v*b.d[i])/b.v;
            z.dd[i]=(a.dd[i]-2*z.d[i]*b.d[i]-z.v*b.dd[i])/b.v;
        }
        return z;
    }
    friend J logj(const J&a){
        J z(logb(a.v));
        for(int i:{0,1}){
            z.d[i]=a.d[i]/a.v;
            z.dd[i]=a.dd[i]/a.v-z.d[i]*z.d[i];
        }
        return z;
    }
    J& addmul(const J&a,const B&b){
        arb_addmul(v.v,a.v.v,b.v,prec);
        for(int i:{0,1}){
            arb_addmul(d[i].v,a.d[i].v,b.v,prec);
            arb_addmul(dd[i].v,a.dd[i].v,b.v,prec);
        }
        return *this;
    }
};

array<J,2> legendre(B point){
    J h=J::var(point,0);
    J X=1/h,f=X*X-1;
    J ell=logj((X+1)/(X-1));
    J qp=(3*X*ell-(3*X*X-1)/f-3)/2;
    J qpp=3*ell/2-3*X/f+2*X/(f*f);
    return {(f*qpp)/((1-h*h)*power(h,3)),(0-2*qp)/power(h,4)};
}
// The two normalized kernels have positive series coefficients, so each
// derivative through order two is increasing. Evaluate only at h endpoints.
array<J,2> kernels(const J& h){
    B lo=-(-h.v).upper(),hi=h.v.upper();
    test(lo>0&&1>hi,"exterior range");
    auto a=legendre(lo),b=legendre(hi);
    array<J,2> out;
    for(int k:{0,1}){
        out[k].v=hull(a[k].v,b[k].v);
        B d=hull(a[k].d[0],b[k].d[0]),dd=hull(a[k].dd[0],b[k].dd[0]);
        for(int j:{0,1}){
            out[k].d[j]=d*h.d[j];
            out[k].dd[j]=dd*h.d[j]*h.d[j]+d*h.dd[j];
        }
    }
    return out;
}

constexpr int na=8,nx=20;
using Fields=array<J,5>;
using Response=array<J,4>;
using Row=array<Fields,nx+1>;
B data[5][na+1][nx+1];

void read(){
    int da,dx,dy,n;
    test(bool(cin>>dy>>da>>dx>>n)&&dy==8&&da==na&&dx==nx&&n==96,"shape");
    string s;
    int pos=128;
    for(int l=1;l<=n;l++){
        int i,j;test(bool(cin>>i>>j)&&i==pos&&i<j,"seam");pos=j;
        for(int r=0;r<=dy;r++)for(auto&f:data)for(auto&v:f)for(auto&x:v){
            test(bool(cin>>s),"coefficient");
            if(l==n&&r==1)x=B(s)/power(B(2),52);
        }
    }
    test(pos==1048576&&!(cin>>s),"surface edge");
}

array<J,nx+1> cheb(B a,int dim,int n){
    J x=J::var(a,dim);
    array<J,nx+1> t;t[0]=1;t[1]=x;
    for(int m=2;m<=n;m++){
        auto& f=t[m];f=2*x*t[m-1]-t[m-2];
        // Intersect with the sharp absolute Chebyshev derivative bounds
        // on [-1,1]. Only points of the exact rectangle are needed.
        auto clip=[](B& r,int k){
            B v=rad(B(k)),u;
            test(arb_intersection(u.v,r.v,v.v,prec),"intersection");
            r=u;
        };
        clip(f.v,1);clip(f.d[dim],m*m);clip(f.dd[dim],m*m*(m*m-1)/3);
    }
    return t;
}
using Section=pair<array<J,2>,Row>;
Section along(B x){
    Row a;
    auto t=cheb(x,0,na);
    for(int k=0;k<=nx;k++)for(int f=0;f<5;f++)
        for(int j=0;j<=na;j++)a[k][f].addmul(t[j],data[f][j][k]);
    J A=(11+7*J::var(x,0))/32;
    return {kernels(A/(1+A)),a};
}
Response errors(const Section& sec,B x,B y){
    Fields v;
    auto b=cheb(y,1,nx);
    for(int k=0;k<=nx;k++)for(int i=0;i<5;i++)v[i]=v[i]+sec.second[k][i]*b[k];
    const auto& [t,vl,vh,ll,lh]=v;
    const auto& [fh,fv]=sec.first;
    J a=(11+7*J::var(x,0))/32;
    J h=a/(1+a),c=h/(1+h);
    J den=fv+t*(1-h)*fh;
    J num=2-t+t*h;
    if(!(den.v>0&&num.v>0&&t.v>0&&vl.v>0&&vh.v>0))throw domain_error("split");
    J logl=logj(J(scale(8,15)))+logj(num)-logj(den)-5*logj(h);
    J y0=(2*logl-11)/8;
    J fi=(239094+y0*(98826+y0*(20513-2903*y0)))/100000;
    J fq=(155483+y0*(126403+y0*(-1657+y0*(-10051+4952*y0))))/100000;
    Response z;
    for(int i:{0,1}){
        J q=1+J(scale(8,5))*((i?lh:ll)/a+1-t*(1+c))/(den*power(1+h,4));
        if(!(q.v>0))throw domain_error("split");
        z[i]=fi-logj(a)+logj(6*(i?vh:vl)+2*a)+3*logj(c);
        z[2+i]=fq-logj(q);
    }
    return z;
}
using Key=pair<double,double>;
using Scores=array<B,4>;
map<Key,Section> sections;
map<Key,Scores> edges;
const Section& section(double x,double r){
    Key k{x,r};
    auto it=sections.find(k);
    if(it!=sections.end())return it->second;
    return sections.emplace(k,along(B(x)+rad(B(r)))).first->second;
}
const Scores& corner(double x,double y){
    Key k{x,y};
    auto it=edges.find(k);
    if(it!=edges.end())return it->second;
    Scores scores;
    const auto u=errors(section(x,0),x,y);
    for(int i=0;i<4;i++)scores[i]=mag(u[i].v);
    return edges.emplace(k,scores).first->second;
}
long leaves=0;
array<B,2> worst;
int depthMax=0;
void verify(double x,double y,double dx,double dy,int depth){
    test(depth<40,"mesh");
    bool cutX=dx>=dy;
    if(depth>=6)try{
        auto z=errors(section(x,dx),B(x)+rad(B(dx)),B(y)+rad(B(dy)));
        const auto& a=corner(x-dx,y-dy);
        const auto& b=corner(x+dx,y-dy);
        const auto& c=corner(x-dx,y+dy);
        const auto& d=corner(x+dx,y+dy);
        bool accept=true;
        Scores s;
        B peak;
        for(int i=0;i<4;i++){
            int kind=i/2;
            B ex=mag(z[i].dd[0])*dx*dx/2,ey=mag(z[i].dd[1])*dy*dy/2;
            s[i]=symmax(hull(a[i],b[i]),hull(c[i],d[i]))+ex+ey;
            test(arb_is_finite(s[i].v),"finite");
            B target=scale(kind?9795:5070,1000000);
            if(!(target>s[i])){
                accept=false;
                if((ex+ey)>peak){peak=ex+ey;cutX=ex>ey;}
            }
        }
        if(accept){
            for(int i=0;i<4;i++)if(s[i].upper()>worst[i/2])worst[i/2]=s[i].upper();
            leaves++;
            depthMax=max(depthMax,depth);
            return;
        }
    }catch(const domain_error&){}
    if(cutX){
        verify(x-dx/2,y,dx/2,dy,depth+1);
        verify(x+dx/2,y,dx/2,dy,depth+1);
    }else{
        verify(x,y-dy/2,dx,dy/2,depth+1);
        verify(x,y+dy/2,dx,dy/2,depth+1);
    }
}
}
int main(){
    read();
    verify(0,0,1,1,0);
    for(int i:{0,1}){
        B ratio;
        arb_exp(ratio.v,worst[i].v,prec);
        test(scale(i?985:510,100000)>ratio-1,"relative error");
    }
    cout<<"PASS. Closed-form surface, "<<leaves<<" rectangles, depth "<<depthMax<<endl;
    cout<<"absolute log errors <= "<<worst[0]<<" and "<<worst[1]<<endl;
}
