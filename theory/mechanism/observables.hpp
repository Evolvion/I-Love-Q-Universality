#pragma once
#define AFFINE_DIM 8
#define AFFINE_REBOX 2
#include "surface.hpp"
#include "elementary.hpp"
using namespace enclosed;
struct Outputs {E lam,moi,quad,W;};
static int order;
static double tol;
[[maybe_unused]] static Outputs reference(I pc) {
    kappa=0.;X0=.0625;
    I p;
    State y=center(pc,p,false,0);
    y[4]=0; // the unique uniform radial auxiliary solution w=0
    Layer{0,1,0,p}.advance(y,order,tol);
    auto [x,z,yi,h,w,B]=y;
    I a=yi-x/z;
    I lam=deform(z,a),Iu=h/((6+2*h)*z*z*z),Q=spinQ(z,a,h,B);
    I W=Iu*Iu*(Q-1)-lam;
    I c=(1-square((1+pc)/(1+3*pc)))/2;
    assert((z-c).box().l<=0&&(z-c).box().h>=0);
    assert(W.positive());
    cout<<"Uniform reference, p_c "<<pc<<" C "<<z<<" L "<<lam<<" I "<<Iu<<" Q "<<Q<<" W "<<W<<endl;
    return {lam.box(),Iu.box(),Q.box(),W.box()};
}
struct Moments{
    // At pressure p the uniform-ball mixing weight is X^(3/2) (-d epsilon).
    array<E,3> m{};
    double zmax=0, imin=1;
    void add(E x,E de) {
        E a=square(x)*root(x)*de;
        for(auto& u:m){u=u+a;a=a*x;}
    }
    void visit(const Layer& layer,double clock,double h,const Curve& poly,const State& error){
        constexpr int parts=1024;
        array<vector<E>,2> coeff;
        for(int i=0;i<2;++i)for(auto& a:poly[i].a)coeff[i].push_back(a.box());
        E Xerr=join(0,error[0].box()),Zerr=join(0,error[1].box());
        // subinterval length and endpoints are exactly dyadic
        const double ds=h/parts;
        E de=(layer.span*layer.k).box()*ds;
        for(int j=0;j<parts;j++){
            E time(j*ds,(j+1)*ds);
            E x,z;
            for(int i=int(coeff[0].size())-1;i>=0;i--){
                x=coeff[0][i]+time*x; z=coeff[1][i]+time*z;
            }
            zmax=max(zmax,(z+Zerr).h);
            E xx=x+Xerr,zz=z+Zerr;
            E ed=layer.ebase.box()+(layer.k*layer.span).box()*(1-E(clock)-time);
            // A lower bound at every radius in this step. The current
            // substep's partial weight in the integral is nonnegative.
            E u=exactE(2,5)*(m[0]+square(xx)*root(xx)*ed)/(3*xx*root(xx)*zz);
            imin=min(imin,u.l);
            add(xx,de);
        }
    }
};
