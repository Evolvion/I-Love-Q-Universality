#pragma once
#include "interval.hpp"
// On the inner EOS e=1+kappa*p use u=x/x0, x=4*pi*e0*r^2. The state here is
// (p, z/x, y, eta, w, B). w is the inverse Riccati variable for radial stability.
static thread_local double X0=1./16., kappa=3.;
const int orderC=17;
using Curve=Row<Poly>;
static Poly coordinate(){Poly u(0);u.add(1.);return u;}
static Curve center_rhs(const Curve& r){
    Poly x=X0*coordinate(),p=r[0],v=r[1],y=r[2],h=r[3],w=r[4];
    Poly e=1.+kappa*p,H=e+p,D=1.-2.*x*v,J=x*(v+p),g=J/D;
    Poly R=.5*((H-2.*v)/(v+p)-2.*g-y), b=2.*x*H/(3.*D), d=h*h/6.;
    Poly B=(2.*R-2.-2.*h+3.*b)*r[5]+(1.+g-J*R*g)*(b+d)-.5*R*(b-d);
    return { -H*J/D,e-3.*v,
        -y*y-((1.-x*(e-p))*y+x*(5.*e+9.*p+kappa*H)-6.)/D+4.*g*g,
        -h*h-3.*h+x*H*(4.+h)/D,
        kappa/H-3.*w+(x*(e-v)+3.*J)/D*w+H*(g*g+4.*g-2.*x*p/D)*w*w,B};
}
// These floating coefficients only propose a tube. No accuracy assumption
// about this recurrence is used by the sign tests.
static Curve propose(double q){
    Curve c={q,(1.+kappa*q)/3.,2.,0.,kappa/(3*(1.+(1.+kappa)*q)),0.};
    for(int j=1;j<=orderC;j++){
        degree=j;
        auto f=center_rhs(c);
        double p=f[0].get(j).mid()/(2*j);
        c[0].add(p);
        c[1].add(kappa*p/(2*j+3));
        c[2].add(f[2].get(j).mid()/(2*j+5));
        c[3].add(f[3].get(j).mid()/(2*j+3));
        c[5].add(f[5].get(j).mid()/(2*j+3));
        c[4].add((f[4].get(j).mid()-kappa*(kappa+1)*p/pow(1+(kappa+1)*q,2))/(2*j+3));
    }
    return c;
}
// Strict derivative at the first contact with a tube face. Clear positive
// factors D, D^2 or D^2 H. Use a constant perturbation to enclose each
// noncontact component at an arbitrary point of u in [0,1].
static bool check_center(const Curve& c,I q,double pad,State& end,bool print,I checkedSlope){
    degree=180; // no truncation for residual polynomials, degree <= 8*17+5
    const double mult[6]={1,3.,7.,5.,12.,12.};
    Poly u=coordinate(),x=X0*u;
    for(int i=0;i<6;i++){
        double d=pad*mult[i];
        end[i]=c[i].eval(1.)+range((i==0?2.:1.)*d);
        for(int sign:{-1,1}){
            Curve f=c;
            for(int j=0;j<6;j++){
                if(i==j)f[j]=c[j]+(sign*d)*(j==0?1.+u:Poly(1.));
                else f[j]=c[j]+range((j==0?2.:1.)*mult[j]*pad);
            }
            const auto& p=f[0];const auto& v=f[1];const auto& y=f[2];
            const auto& h=f[3];const auto& w=f[4];
            Poly e=1.+checkedSlope*p,H=e+p,D=1.-2.*x*v,J=x*(v+p),D2=D*D;
            Poly dy=2.*u*f[i].derivative();
            Poly res;
            if(i==0)res=2.*p.derivative()*D+X0*H*(v+p);
            if(i==1)res=dy-e+3.*v;
            if(i==2)res=(dy+y*y)*D2+((1.-x*(e-p))*y+x*(5.*e+9.*p+checkedSlope*H)-6.)*D-4.*J*J;
            if(i==3)res=(dy+h*h+3.*h)*D-x*H*(4.+h);
            if(i==4)res=((dy+3.*w)*H-checkedSlope)*D2-(x*(e-v)+3.*J)*w*D*H-H*H*(J*J+4.*J*D-2.*x*p*D)*w*w;
            // Clear the positive denominator 24 (v+p) D^3.
            if(i==5){
                Poly U=v+p, L=(H-2.*v)*D-(2.*J+y*D)*U, B=f[5];
                res=24.*U*D2*D*dy-24.*D2*(L-2.*U*D*(1.+h)+2.*x*H*U)*B
                    -(4.*U*D*(D+J)-2.*J*J*L)*(4.*x*H+D*h*h)+L*D*(4.*x*H-D*h*h);
            }
            assert(res.n()<degree);
            double merit=1.e30;
            for(int j=0;j<16;j++){
                I t{j/16.,(j+1)/16.};
                if(!D.eval(t).positive()||!H.eval(t).positive()||!w.eval(t).positive()||!p.eval(t).positive()||!v.eval(t).positive())return false;
                merit=min(merit,(sign*res.eval(t)).box().l);
            }
            if(print)cerr<<i<<" "<<sign<<" contact "<<merit/pad<<'\n';
            if(!(merit>0))return false;
        }
    }
    State init{q,(1+checkedSlope*q)/3,2.,0.,I(checkedSlope)/(3*(1+(1+checkedSlope)*q)),0.};
    for(int i=0;i<6;i++)if(!(init[i]-c[i].get(0)).box().inside(rangeE(mult[i]*pad)))return false;
    return true;
}
static State center(I q,I& p,bool print=false,I checkedSlope=I(kappa)){
    auto f=propose(q.mid());State result;
    // Approximate derivatives construct the tube only. Its residual signs
    // are verified for every value of the shared parameters.
    constexpr double h=1.e-5;
    Curve pos=propose(q.mid()+h), neg=propose(q.mid()-h);
    for(int i=0;i<6;i++)for(int j=0;j<=orderC;j++){
        double slope=(pos[i].a[j].mid()-neg[i].a[j].mid())/(2*h);
        for(int v=0;v<AFFINE_DIM;v++)f[i].a[j].c[v]=E(q.c[v].mid()*slope);
    }
    double d=4.e-14;
    while(d<1.e-3){
        if(check_center(f,q,d,result,print,checkedSlope)){
            if(print)cerr<<"center pad "<<d<<" "<<result<<'\n';
            p=result[0];
            return {X0,X0*result[1],result[2],result[3],result[4],result[5]};
        }
        d*=4;
    }
    throw runtime_error("center enclosure failed");
}
