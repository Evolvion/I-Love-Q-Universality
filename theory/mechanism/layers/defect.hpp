#pragma once
#include "proposal.hpp"

// Cleared s*dY/ds - F, as full polynomials in the local slab coordinate.
// The multipliers in the returned vector are strictly positive.
Vec<P> cleared(const Slice& d,const Vec<P>& y){
    const P &s=d.s,&p=d.p,&dp=d.dp,&rho=d.e,&de=d.de;
    const auto& [S,h,t,e,b,l,N,R]=y;
    Vec<P> v;
    for(int i=0;i<nv;++i)v[i]=s*y[i].diff()*P(B(1)/d.ds);
    P U=h+p,H=rho+p,X=s*S,f=1-2*X*h,G=X*U,D=H*U,K=S*D,Z=X*e*e;
    return {
        (v[0]+S)*D-2*dp*f,
        v[1]*K-dp*f*(rho-3*h),
        v[2]*K*U-dp*(2*U+t*((3-2*t)*U*f+(2*U+H)*G-2*(rho+3*p)*f)),
        v[3]*K-dp*(-e*(5+X*e)*f+H*(4+X*e)),
        v[4]*K*f-dp*(((-2*t-4-2*X*e)*f+2*X*H)*b*f+
           ((f+G*(1+t*G))*(4*H+Z*f)+P(rat(1,2))*t*(4*H-Z*f)*f)*P(rat(1,6))),
        (v[5]+l)*H-dp,
        v[6]*K-dp*(f*H-(3*f+X*H)*N),
        v[7]*K*f-f*f*(de-3*dp*R)-X*f*(dp*(H+U)-de*U)*R
                 -dp*X*(X*U*U+(4*U-2*p)*f)*R*R
    };
}
// Fallback for a rapidly varying ratio. Subdivide only the slope check.
B split_speed(const Slice& d,const B& ade,int limit,B lo=0,B hi=1,int depth=0){
    B x=hull(lo,hi);
    B inverse=(d.de.val(x)+rad(ade))/d.dp.val(x);
    if(inverse>1&&limit>inverse)return 1/inverse;
    test(depth<14,"causality or floor");
    B mid=(lo+hi)/2;
    return hull(split_speed(d,ade,limit,lo,mid,depth+1),
                split_speed(d,ade,limit,mid,hi,depth+1));
}
struct Slab {
    B s,p,dp,e,de;
    Vec<B> box;
    B S,H,U,f,speed;
    Slab(const Slice& d,const Vec<P>&y,const B&ae,const B&ade,const Vec<B>&a,
         const B& extra,int limit):s(d.s.box()),p(d.p.box()),dp(d.dp.box()),
            e(d.e.box()+rad(ae)),de(d.de.box()+rad(ade)){
        for(int i=0;i<nv;i++)box[i]=y[i].box()+rad(a[i]+extra);
        S=box[0];H=e+p;U=box[1]+p;f=1-2*s*S*box[1];
        test(S>0&&H>0&&U>0&&f>0&&box[1]>0&&p>0&&e>p&&dp>0,"physical inequalities");
        // Preserve the correlation of numerator and denominator on narrow slabs.
        B r=(d.de[0]/d.dp[0]).mid();
        B inverse=r+((d.de-P(r)*d.dp).box()+rad(ade))/dp;
        if(limit==0){
            // Exact affine chord e=1+jump+100*(p-xt). The speed is exactly
            // 1/100, including at the one-sided limits. Confirm the boxes.
            test(inverse>99 && 101>inverse && de>dp,"chord derivative");
            speed=rat(1,100);
        }else speed=(inverse>1&&limit>inverse)?1/inverse:split_speed(d,ade,limit);
        test(box[7]>0,"radial ratio");
    }
    Vec<B> multipliers()const{
        B D=H*U,K=S*D;
        return {D,K,K*U,K,K*f,H,K,K*f};
    }
    Vec<B> curvature(const Vec<B>& a,B ae,B ade)const{
        using DB=Der<B>;using DD=Der<DB>;
        auto jet=[](B v,B r=0)->DD{return {{v,rad(r)},{rad(r),0}};};
        Vec<DD> y;
        for(int i=0;i<nv;++i)y[i]=jet(box[i],a[i]);
        auto F=flow<DD>(jet(s),jet(p),jet(dp),jet(e,ae),jet(de,ade),y);
        Vec<B> result;
        for(int i=0;i<nv;++i)result[i]=mag(F[i].d.d);
        return result;
    }
    Mat<B> jacobian()const{
        auto j=jac(s,p,dp,e,de,box);
        for(int i=0;i<nv;++i)for(int k=0;k<nv;++k)
            j[i][k]=k==i?j[i][k].upper():mag(j[i][k]);
        return j;
    }
};

B bigger(B x,B y){return x.upper()>y.upper()?x.upper():y.upper();}
B smaller(B x,B y){return x.upper()>y.upper()?y.upper():x.upper();}
const B tube("1e-9");

// Validate a uniform enclosure of the error on the current time segment.
// Work in log s for regular steps. At s=0 require all faces to point inward.
Vec<B> enclose(const Vec<B>& in,const Vec<B>& err,const Mat<B>& J,B length,bool singular){
    auto r=in;
    const B tiny("1e-60");
    for(int it=0;it<160;++it){
        bool pass=true;
        for(int i=0;i<nv;++i){
            B b=err[i],a=J[i][i];
            for(int j=0;j<nv;++j)if(i!=j)b=b+J[i][j]*r[j];
            B need;
            if(singular){
                test(-a>0,"central damping");
                need=bigger(in[i],b/(-a));
            }else{
                need=in[i]+length*(b+bigger(0,a)*r[i]);
                if(-a>0)need=smaller(need,bigger(in[i],b/(-a)));
            }
            if(!(r[i]>need)){
                r[i]=(need*rat(101,100)+tiny).upper();
                if(!(tube>r[i])){
                    cerr<<"component "<<i<<" radius "<<r[i]<<" in "<<in[i]
                        <<" defect "<<err[i]<<" Jii "<<a<<" iteration "<<it<<endl;
                    test(false,"tube exceeded");
                }
                pass=false;
            }
        }
        if(pass)return r;
    }
    throw runtime_error("comparison did not close");
}
Vec<B> transport(const Slice& d,Vec<B> r,const Vec<B>& err,const Slab& tubeBox){
    const auto j=tubeBox.jacobian();
    if(arb_is_zero(d.s0.v))return enclose(r,err,j,0,true);
    int parts=(10*d.ds>d.s0)?12:1;
    test(d.s0>0,"positive s");
    for(int k=0;k<parts;k++)r=enclose(r,err,j,d.ds/(parts*d.s0+k*d.ds),false);
    return r;
}
