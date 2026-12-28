#pragma once
#include "../ball.hpp"
// Both verifiers integrate every state. The first ns entries are matched.
constexpr int nv=8;
#ifdef MATCH_STATIC_ONLY
constexpr int ns=5;
#else
constexpr int ns=7;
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
    B xt,lo,hi,tip,span,endCorrection,jump;
    int nlo,nhi,nt,m;
    bool fine,chord,diagnostic=false;
    array<vector<B>,2> x,coef,edge;
    array<array<int,ns>,2> active;
    B number(){string t;test(bool(cin>>t),"missing decimal");return B(t);}
    Law(bool sly,bool refined, bool useChord):
        xt(sly?rat(38,1000):rat(95,10000)),
        lo(centre(xt,sly?rat(312,1000):rat(222,1000))),
        hi(centre(xt,sly?rat(56,100):rat(36,100))),
        nlo(refined?96:64),nhi(refined?64:40),nt(refined?16:10),fine(refined),chord(useChord){
        span=number(); endCorrection=number();
        test(arb_is_zero(endCorrection.v),"this calculation requires exact rejoin");
        auto excess=[&](B w){
            return (rat(11,10)-xt*rat(5,14))*power(root(1+w,19),5)
                   +xt*(1+w)*rat(5,14)-1-100*xt*w;
        };
        // A zero width tag selects the unique positive zero, not a decimal.
        if(!chord){
            jump=0;
        }else if(arb_is_zero(span.v)){
            B a=0,b=rat(1,5);
            test(excess(a)>0 && 0>excess(b),"isolating bracket");
            for(int i=0;i<180;i++){
                B mid=((a+b)/2).mid(),z=excess(mid);
                if(z>0)a=mid;
                else if(0>z)b=mid;
                else test(false,"indeterminate sign");
            }
            test(excess(a)>0 && 0>excess(b),"root not isolated");
            span=hull(a,b); jump=0;
        }else{
            jump=excess(span);
            test(jump>0&&rat(1,10)>jump,"residual jump");
        }
        tip=root(1+span,19);
        test(span>0&&lo>tip&&hi>lo,"layer order");
        test(bool(cin>>m)&&m>=ns&&m<256,"spline count");
        for(int j=0;j<2;j++){
            auto a=j?lo:tip,b=j?hi:lo;
            auto& z=x[j];z.resize(m+1);z[0]=0;z[m]=1;
            for(int i=1;i<m;i++)z[i]=number();
            for(int i=1;i<=m;i++)test(z[i]>z[i-1],"knot order");
            auto& u=edge[j];u.resize(m+1);u[0]=a;u[m]=b;
            for(int i=1;i<m;i++)u[i]=root(power(a,5)+z[i]*(power(b,5)-power(a,5)),5);
            coef[j].resize(m+2);
            for(int i=1;i<=m;i++)coef[j][i]=number();
            int last=0;
            for(auto& k:active[j]){
                test(bool(cin>>k)&&k>last&&k<=m,"active index");last=k;
            }
        }
    }
    // Clamped quadratic B-splines with two zero endpoint controls.
    // On knot span [z[k],z[k+1]], the only active indices are k,k+1,k+2.
    P spline(const P& y,int phase,const Params& d)const{
        int j=(phase-3)/m,k=(phase-3)%m;
        const auto& z=x[j];
        B a=power(j?lo:tip,5),b=power(j?hi:lo,5);
        P u=(y-P(a))*P(1/(b-a));
        auto c=[&](int i){
            B t=coef[j][i];
            for(int h=0;h<ns;h++)if(active[j][h]==i)t=t+d[j*ns+h];
            return P(t);
        };
        B h=z[k+1]-z[k];
        P L=power(P(z[k+1])-u,2)*P(1/(h*(z[k+1]-z[max(k-1,0)])));
        P R=power(u-P(z[k]),2)*P(1/(h*(z[min(k+2,m)]-z[k])));
        return L*c(k)+(1-L-R)*c(k+1)+R*c(k+2)+(1-u)*P(j?B(0):endCorrection);
    }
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
        if(phase==2){
            if(l.chord)e=P(1+l.jump)+100*(p-P(l.xt));
            else e=e-P(rat(1,10))*(P(1+l.span)-P(B(1)/l.xt)*p)*P(1/l.span);
        }
        if(phase>=3)e=e+l.spline(y,phase,a);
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
