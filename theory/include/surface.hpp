#pragma once
#include "flow.hpp"
static I spinQ(I C,I y,I eta,I B){
    // x_ext=1/C-1. Expand the Legendre function of the second kind
    // Q_2(x_ext) in w=1/x_ext. The decaying profiles are
    // hK=(x_ext^2-1) Q_2'', vK=-2 Q_2'.
    I f=1-2*C,w=C/(1-C),U=-C*(1+C/f+y/2);
    assert(w.box().l>0 && w.box().h<.5 && f.positive() && eta.positive());
    I s=0.,t=0.;
    for(int m=67;m>=3;m-=2){
        I c=exact(m-1,m+2);
        s=s*w*w+(m+1)*c;
        t=t*w*w+2*c;
    }
    // Factor out w^3 and w^4. The next relative power is 66.
    // The remaining coefficients are < 70+2j and < 2 respectively.
    I start=1;for(int j=0;j<66;j++)start=start*w;
    I om=1-w*w;
    s=s+range((start*(70/om+2*w*w/(om*om))).absmax());
    t=t+range((start*2/om).absmax());
    I hK=(1-w*w)*w*w*w*s,vK=w*w*w*w*t;
    assert((vK-U*hK).positive());
    return 1+exact(8,5)*C*C*C*C*(36*B/(eta*eta)+1+U*(1+1/C))/(vK-U*hK);
}

struct Node{double p,e;};
inline I mass2(I x,I z,I base){
    E pi(3.14159265358979,3.14159265358980);
    E cc=square(E(29979245800.)), G=E(66743.)/1.e12, solar=E(198841)*1.e14*1.e14;
    return (square(z)*x/base)*I(cc/(4*pi*G*1.e15)*square(cc/(G*solar)));
}
static constexpr double slope=1025./1024.;
