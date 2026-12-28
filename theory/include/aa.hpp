// Affine interval forms over a fixed number of independent parameters in [-1,1].
// The nonlinear remainder is placed into the interval constant m.
#ifndef AFFINE_DIM
#define AFFINE_DIM 2
#endif
struct I{
    E m;
    array<E,AFFINE_DIM> c{};
    I(double a=0):m(a){}
    I(double a,double b):m(a,b){}
    I(E a):m(a){}
    I(E a,E r,E s):m(a),c{r,s}{}
    E span()const{
        E w=E(-1.,1.)*c[0];
        for(int i=1;i<AFFINE_DIM;i++)w=w+E(-1.,1.)*c[i];
        return w;
    }
    bool zero()const{
        for(auto e:c)if(e.absmax()!=0)return false;
        return m.absmax()==0;
    }
    E box()const{return m+span();}
    double mid()const{return m.mid();}
    double width()const{return box().width();}
    double absmax()const{return box().absmax();}
    bool positive()const{return box().positive();}
    bool inside(I a)const{return box().inside(a.box());}
};
inline ostream& operator<<(ostream& o,I z){return o<<z.box();}
inline I operator-(I a){
    a.m=-a.m;
    for(E& v:a.c)v=-v;
    return a;
}
inline I operator+(I a,I b){
    I r(a.m+b.m);
    for(int i=0;i<AFFINE_DIM;i++)r.c[i]=a.c[i]+b.c[i];
    return r;
}
inline I operator-(I a,I b){
    I r(a.m-b.m);
    for(int i=0;i<AFFINE_DIM;i++)r.c[i]=a.c[i]-b.c[i];
    return r;
}
inline I operator*(I a,I b){
    I r(a.m*b.m+a.span()*b.span());
    for(int i=0;i<AFFINE_DIM;i++)r.c[i]=a.m*b.c[i]+a.c[i]*b.m;
    return r;
}
inline I reciprocal(I a){
    E z=E(1)/a.m;
    E r=a.span();
    I v(z+(z*z)*(r*r)/a.box());
    for(int i=0;i<AFFINE_DIM;i++)v.c[i]=-a.c[i]*z*z;
    return v;
}
inline I operator/(I a,I b){return a*reciprocal(b);}
inline I square(I a){return a*a;}
inline I range(double v){return {-v,v};}
inline I exact(int n,int d){return I(n)/d;}
inline I join(I a,I b){return join(a.box(),b.box());}
