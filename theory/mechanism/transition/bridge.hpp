#pragma once
#include "../ball.hpp"
// The baryon variant imposes one more equality per star.
constexpr int nv=8;
#ifdef MATCH_BARYONS
constexpr int ns=7;
#else
constexpr int ns=6;
#endif
template<class T>using Vec=array<T,nv>;
template<class T>using Mat=array<Vec<T>,nv>;
using Params=array<B,2*ns>;
using Cols=array<B,ns>;
B rat(int a,int b){return B(a)/b;}
B centre(B x,B a){
    B y=11*a/(25-11*a);
    return root((rat(11,10)-x*rat(5,14))*y/(x*(1-rat(5,14)*y)),14);
}
struct Law {
    B xt,lo,hi,tip,span;
    int nlo,nhi,nt;
    static B width(bool sly){return ns==6?rat(3,100):(sly?rat(1,1000):rat(1,100));}
    Law(bool sly,bool refined):
        xt(sly?rat(38,1000):rat(95,10000)),
        lo(centre(xt,sly?rat(312,1000):rat(222,1000))),
        hi(centre(xt,sly?rat(56,100):rat(36,100))),
        tip(root(1+width(sly),19)),span(width(sly)),
        nlo(refined?96:64),nhi(refined?64:40),nt(refined?8:4){}
};
// tau=(p/p_t)^(1/19), y=tau^5, s=1-tau/tau_c.
struct Slice{
    B s0,ds;
    P s,p,dp,e,de; // dp and de here are -d/ds
    Slice(const Law& l,B tc, B t0,B end,int phase,int i,int count,const Params& a){
        B start=1-t0/tc;
        if(phase!=2 && arb_equal(t0.v,tc.v))start=0;
        ds=(t0-end)/(tc*count);
        s0=start+i*ds;
        test(ds>0,"order");
        s=P(s0);s.set(1,ds);
        P tau=P(tc)*(1-s);
        P y=power(tau,5);
        p=P(l.xt)*power(tau,19);
        e=P(rat(11,10)-l.xt*rat(5,14))*y+P(rat(5,14))*p;
        if(phase==2)e=e-P(rat(1,10))*(P(1+l.span)-P(B(1)/l.xt)*p)*P(1/l.span);
        if(phase==0||phase==1){
            auto u=(P(power(t0,5))-y)*P(B(1)/(power(t0,5)-power(end,5)));
            auto w=2*u-1;
            P b0=1,b1=w,v=P(a[phase*ns])+P(a[phase*ns+1])*w;
            for(int j=2;j<ns;++j){
                auto next=2*w*b1-b0;
                b0=b1;b1=next;v=v+P(a[phase*ns+j])*next;
            }
            e=e+4*u*(1-u)*v;
        }
        dp=p.diff()*P(-B(1)/ds);de=e.diff()*P(-B(1)/ds);
    }
};
template<class T>
Vec<T> flow(T s,T p,T dp,T rho,T de,const Vec<T>&y){
    auto [S,h,t,e,b,hd,N,R]=y;
    T X=s*S,U=h+p,H=rho+p,f=1-2*X*h,K=dp*f/(S*H*U),a=H/f,g=X*U/f;
    return {(2*K-1)*S,K*(rho-3*h),
            K*(2/f+t*(3-2*t+X*(2*U+H)/f-2*(rho+3*p)/U)),
            K*(-e*(5+X*e)+a*(4+X*e)),
            K*((-2*t-4+2*X*(a-e))*b+((1+g*(1+t*X*U))*(4*a+X*e*e)+t*(4*a-X*e*e)/2)/6),
            dp/H-hd,K*(H-(3+X*a)*N),
            (f*(de-3*dp*R)/(S*U)+s*(dp*(H/U+1)-de)*R+s*dp*(g+4-2*p/U)*R*R)/H};
}
Vec<B> initial(const Slice& d){
    B p=d.p[0],dp=d.dp[0],e=d.e[0],de=d.de[0],h=e/3,H=e+p;
    return {2*dp/(H*(h+p)),h,rat(1,2),4*H/5,H/6,dp/H,H/3,de/(3*dp)};
}
Mat<B> jac(B s,B p,B dp,B e,B de,const Vec<B>&a){
    Mat<B> diff;
    for(int j=0;j<nv;j++){
        Vec<Der<B>> b;
        for(int i=0;i<nv;i++)b[i]={a[i],B(i==j)};
        auto v=flow<Der<B>>(s,p,dp,e,de,b);
        for(int i=0;i<nv;i++)diff[i][j]=v[i].d;
    }
    return diff;
}

template<int dim>using Square=array<array<B,dim>,dim>;
template<int dim>Square<dim> invert(Square<dim> a){
    Square<dim> I;
    for(int i=0;i<dim;i++)I[i][i]=1;
    for(int i=0;i<dim;i++){
        int pivot=i;
        for(int j=i+1;j<dim;j++)if(mag(a[j][i])>mag(a[pivot][i]))pivot=j;
        swap(a[i],a[pivot]);swap(I[i],I[pivot]);
        B d=a[i][i];
        test(!arb_contains_zero(d.v),"pivot");
        for(int j=0;j<dim;j++){
            a[i][j]=(a[i][j]/d).mid();I[i][j]=(I[i][j]/d).mid();
        }
        for(int k=0;k<dim;k++)if(k!=i){
            B f=a[k][i];
            for(int j=0;j<dim;j++){
                a[k][j]=(a[k][j]-f*a[i][j]).mid();
                I[k][j]=(I[k][j]-f*I[i][j]).mid();
            }
        }
    }
    return I; // Only a proposal, verified by the final residual.
}
