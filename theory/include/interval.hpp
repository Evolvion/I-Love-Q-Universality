#pragma once
#include <array>
#include <vector>
#include <cmath>
#include <cassert>
#include <iostream>
#include <sstream>
#include <iomanip>
#include <algorithm>
#include <cfenv>
#include <limits>
#include <string>
#include <stdexcept>
using namespace std;
#if defined(NDEBUG) || defined(__FAST_MATH__)
#error Enable assertions and disable fast math
#endif
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
inline double down(double a){if(!isfinite(a))throw overflow_error("overflow");return nextafter(a,-INFINITY);}
inline double up(double a){if(!isfinite(a))throw overflow_error("overflow");return nextafter(a,INFINITY);}
struct E{
    double l,h;
    E(double a=0):l(a),h(a){}
    E(double a,double b):l(a),h(b){assert(a<=b);}
    double mid()const{return l+.5*(h-l);}
    double absmax()const{return max(abs(l),abs(h));}
    double width()const{return h-l;}
    bool inside(E a)const{return l>a.l && h<a.h;}
    bool positive()const{return l>0;}
};
inline ostream& operator<<(ostream& o,E z){return o<<'['<<z.l<<','<<z.h<<']';}
inline E operator-(E a){return {-a.h,-a.l};}
inline E operator+(E a,E b){return {down(a.l+b.l),up(a.h+b.h)};}
inline E operator-(E a,E b){return {down(a.l-b.h),up(a.h-b.l)};}
inline E operator*(E a,E b){
    double p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;
    return {down(min(min(p,q),min(r,s))),up(max(max(p,q),max(r,s)))};
}
inline E operator/(E a,E b){
    if(!(b.l>0||b.h<0))throw domain_error("division across zero");
    return a*E(down(1/b.h),up(1/b.l));
}
inline E square(E a){return a*a;}
inline E rangeE(double v){return {-v,v};}
inline E exactE(int n,int d){return E(n)/d;}
inline E join(E a,E b){return {min(a.l,b.l),max(a.h,b.h)};}

#include "aa.hpp"
template<typename T> using Row=array<T,6>;
using State=Row<I>;
inline ostream& operator<<(ostream& o,const State& v){for(I x:v)o<<x<<' ';return o;}
static thread_local int degree=20;
struct Poly{
    vector<I> a;
    Poly():a(1){}
    Poly(double x):a(1,I(x)){}
    Poly(I x):a(1,x){}
    explicit Poly(const vector<I>&v):a(v){}
    int n()const{return (int)a.size()-1;}
    I get(int j)const{return j>=0 && j<=n()?a[j]:I(0);}
    I eval(I x)const{I r=a.back();for(int j=n()-1;j>=0;--j)r=a[j]+r*x;return r;}
    Poly derivative()const{
        Poly r;r.a.resize(max(1,n()));
        for(int i=1;i<=n();i++)r.a[i-1]=i*a[i];
        return r;
    }
    void add(I x){a.push_back(x);}
};
inline Poly operator+(const Poly&u,const Poly&v){
    Poly w;int n=min(degree,max(u.n(),v.n()));w.a.resize(n+1);
    for(int i=0;i<=n;i++)w.a[i]=u.get(i)+v.get(i);
    return w;
}
inline Poly operator-(const Poly&u,const Poly&v){
    Poly w;int n=min(degree,max(u.n(),v.n()));w.a.resize(n+1);
    for(int i=0;i<=n;i++)w.a[i]=u.get(i)-v.get(i);
    return w;
}
inline Poly operator-(Poly u){for(auto& i:u.a)i=-i;return u;}
inline Poly operator*(const Poly&u,const Poly&v){
    Poly w;int n=min(degree,u.n()+v.n());w.a.resize(n+1);
    for(int i=0;i<=min(n,u.n());i++)for(int j=0;j<=min(n-i,v.n());j++)w.a[i+j]=w.a[i+j]+u.a[i]*v.a[j];
    return w;
}
inline Poly operator/(const Poly&u,const Poly&v){
    Poly w;w.a.resize(degree+1);
    for(int i=0;i<=degree;i++){
        I g=u.get(i);
        for(int j=1;j<=min(i,v.n());j++)g=g-w.a[i-j]*v.a[j];
        w.a[i]=g/v.a[0];
    }
    return w;
}
