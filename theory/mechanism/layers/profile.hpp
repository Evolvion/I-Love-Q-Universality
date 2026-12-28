#pragma once
#include "defect.hpp"

// Inequalities in ../profile/models.cpp. Use the independent variable x
// within the current s slab. The pressure and density polynomials use the
// unperturbed coefficient vector. The true EOS and trajectory lie in their
// respective tubes over the whole parameter cube.
B bound(const P& p,B x){
    B b;
    for(int j=p.size()-1;j>=0;--j)b=p[j]+x*b;
    return b;
}
struct Profile {
    B amin=1,amax=0,margin=1;
    int cells=0;
    void visit(const Slice& d,const Vec<P>& Y,const Vec<B>&a,B ae,B ade,
        B lo=0,B hi=1,int depth=0){
        auto x=hull(lo,hi);
        B s=bound(d.s,x),S=bound(Y[0],x)+rad(a[0]+tube),h=bound(Y[1],x)+rad(a[1]+tube);
        B X=s*S,m=3*h,f=1-2*X*h,p=bound(d.p,x),rho=bound(d.e,x)+rad(ae);
        B u=p/m,T=1+u,coef=m*T*T/(15*u*f),P=1/(1+coef*X),w=root(P,12),y=1-w;
        B A=(X*h*T/f+5*u/T)/(1+rat(6,5)*P);
        B gap=bigger(-(A-rat(1,8)),A-rat(9,16));
        if(-(-y).upper()>rat(1,4)){
            B q=rho/m;
            if(ns==7)gap=bigger(gap,q-rat(7,2)*power(w,7));
            gap=bigger(gap,power(w,9)*(1+9*power(w,4))-q);
        }else{
            B L;
            if(arb_is_zero(lo.v)&&arb_is_zero(d.s0.v)){
                B de=bound(d.de,x)+rad(ade),dp=bound(d.dp,x);
                B K=de*(rho+p)*(h+p)/(5*dp*f);
                B sum=1;
                for(int j=0;j<11;++j)sum=1+w*sum;
                L=K*sum/(m*coef*P);
            }else{
                test(y>0,"positive y");
                B diff=bound(3*Y[1]-d.e,x)+rad(3*(a[1]+tube)+ae);
                L=diff/(m*y);
            }
            // The broad witness needs the one-sided criterion. For ns=5,
            // q <= 1 follows from the material slope and monotone density.
            if(ns==7)gap=bigger(gap,1+w+rat(2,3)*w*w-L);
            gap=bigger(gap,L-(1+w+w*w+w*w*w+6*power(w,4)/(1+40*y)));
            if(!(rat(1,4)>y)){
                B q=rho/m;
                if(ns==7)gap=bigger(gap,q-rat(7,2)*power(w,7));
                gap=bigger(gap,power(w,9)*(1+9*power(w,4))-q);
            }
        }
        if(!(0>gap)){
            if(depth>16){
                cerr<<"gap "<<gap<<" A "<<A<<" y "<<y<<" q "<<rho/m<<" loc "<<x<<endl;
                throw runtime_error("profile");
            }
            B mid=(lo+hi)/2;
            visit(d,Y,a,ae,ade,lo,mid,depth+1);
            visit(d,Y,a,ae,ade,mid,hi,depth+1);
            return;
        }
        ++cells;
        amin=-bigger(-amin,-A);
        amax=bigger(amax,A);
        margin=smaller(margin,-gap);
    }
};
