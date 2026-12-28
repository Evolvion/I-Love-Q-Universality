#pragma once
#include "interval.hpp"
// Outward bounds for the few non-algebraic functions used in the shell test.
// libm supplies only square-root proposals. Both sides are checked by squaring.
namespace enclosed {
inline double sqrtEdge(double x,bool upper){
    assert(isfinite(x)&&x>=0);
    if(x==0)return 0;
    double y=sqrt(x);
    for(int k=0;k<8;++k){
        assert(y>0);
        E v=square(E(y));
        if((upper && v.l>=x)||(!upper && v.h<=x))return y;
        y=upper?up(y):down(y);
    }
    throw runtime_error("square-root bracket");
}
inline E root(E x){
    return {sqrtEdge(x.l,false),sqrtEdge(x.h,true)};
}
inline E expo(double x){
    assert(isfinite(x)&&abs(x)<128);
    int n=0;E z=x;
    while(z.absmax()>.125){z=z*.5;n++;}
    // For |z| <= 1/8 the degree-12 tail <= 2 (1/8)^13/13! < 1e-21.
    E s=1.;
    for(int i=12;i>=1;--i)s=1.+z*s/i;
    s=s+rangeE(1.e-21);
    for(int i=0;i<n;++i)s=square(s);
    assert(s.positive());return s;
}
inline E expo(E x){return {expo(x.l).l,expo(x.h).h};}
inline E logsmall(E y){
    // Use log y = 2 atanh t. After the t^29 term, the tail is
    // <= 2 (1/3)^31 / (31*(1-1/9)) < 1.3e-16 for y in [1,2].
    assert(y.l>=1 && y.h<=2);
    E t=(y-1)/(y+1),t2=t*t,s=0;
    for(int j=29;j>0;j-=2)s=exactE(1,j)+t2*s;
    return 2*t*s+rangeE(1.3e-16);
}
inline E ln(double x){
    if(!(x>0 && isfinite(x)))throw runtime_error("log domain");
    if(x==1)return 0;
    // Exact dyadic range reduction, including negative exponents.
    int n;double y=2*frexp(x,&n);
    assert(ldexp(y,n-1)==x);
    static const E ln2=logsmall(2);
    return logsmall(y)+(n-1)*ln2;
}
inline E ln(E x){return {ln(x.l).l,ln(x.h).h};}
inline E powpos(E a,E b){return expo(b*ln(a));}
inline E clamp(E x,double l,double h){
    assert(l<=h);return {max(l,min(x.l,h)),max(l,min(x.h,h))};
}
inline E maxzero(E x){return {max(0.,x.l),max(0.,x.h)};}
}
