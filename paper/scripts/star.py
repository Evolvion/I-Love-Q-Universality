"""Floating-point stellar profiles for Figure 1. Membership labels use separate certificates."""
import numpy as np
from math import log,pi,sqrt
from scipy.integrate import solve_ivp
G=6.6743e-8;c0=29979245800.;Ms=1.98841e33
LU=c0/sqrt(G*1e15)          # cm, G=c=1, density unit 1e15 g/cc
MU=c0**2*LU/G/Ms            # solar masses
class Poly:                 # piecewise polytropes, var = log rho
    def __init__(s,r,g,k,a): s.r,s.g,s.k,s.a=map(np.array,(r,g,k,a))
    def seg(s,rc,rmin=1e-12):
        i=int(np.searchsorted(s.r[1:],rc)); hi=rc; out=[]
        while i>=0:
            lo=max(s.r[i],rmin);
            if lo<hi: out.append((i,log(hi),log(lo)))
            hi=lo; i-=1
        return out
    def eos(s,i,x):
        rho=np.exp(x);p=s.k[i]*rho**s.g[i];e=s.a[i]*rho+p/(s.g[i]-1);return p,e,s.g[i]*p,(s.g[i]*p)/(e+p)  # p,e,dp/dx,cs2
IDS=dict(H4=(34669,2909,2246,2144),MPA1=(34495,3446,3572,2887),WFF1=(34031,2519,3791,3660),ENG=(34437,3514,3130,3168),SLy=(34384,3005,2988,2851),APR4=(34269,2830,3445,3348),MS1=(34858,3224,3033,1325),ALF2=(34616,4070,2411,1890))
def read(n):
    d=IDS[n];g=[1.58425,1.28733,.62223,1.35692]+[x/1000 for x in d[1:]]
    k=[6.8011e-9,1.06186e-6,53.2697,3.99874e-8];k=[k[i]*1e15**(g[i]-1) for i in range(4)]
    p=10**(d[0]/1000-15)/c0**2;r5=10**-.3
    k+=[p/r5**g[4],p/r5**g[5]];k.append(k[5])
    r=[0]*7;r[5]=r5;r[6]=1.
    for i in range(1,5): r[i]=(k[i-1]/k[i])**(1/(g[i]-g[i-1]))
    a=[1.]
    for i in range(1,7): a.append(a[-1]+k[i-1]*r[i]**(g[i-1]-1)/(g[i-1]-1)-k[i]*r[i]**(g[i]-1)/(g[i]-1))
    return Poly(r,g,k,a)
class Lin:                  # e = e_j + kap_j (p-p_j), p_j ascending, var = p; jumps allowed
    def __init__(s,p,e,kap): s.p,s.e,s.kap=p,e,kap
    def seg(s,pc):
        out=[];hi=pc
        for i in range(len(s.p)-1,-1,-1):
            if s.p[i]<hi: out.append((i,hi,s.p[i]));hi=s.p[i]
        return out
    def eos(s,i,x): return x,s.e[i]+s.kap[i]*(x-s.p[i]),1.+0*x,1/s.kap[i]
def floorq(w):
    y=1-w;return np.where(w>.75,w**4*(1+34*y)/(1+40*y),w**9*(1+9*w**4))
def ext(c):
    h=v=0.;W=c/(1-c)
    for n in range(3,161,2):
        b=(n-1)/(n+2);h+=(n+1)*b*W**n*(1-W*W);v+=2*b*W**(n+1)
    return h,v
def star(E,xc,rtol=1e-10,prof=False,npt=40):
    segs=E.seg(xc);pc,ec,_,cs=E.eos(segs[0][0],xc)
    # regular centre
    r=1e-3/sqrt(ec+3*pc)
    dp=2*pi/3*(ec+3*pc)*(ec+pc)*r*r
    dpdx=E.eos(segs[0][0],xc)[2]; x0=xc-dp/dpdx
    m=4*pi/3*ec*r**3;A=4*pi*r*r*ec;P=4*pi*r*r*pc
    y=np.array([log(r),m/r**3,.5,4*(A+P)/5/r**2,(A+P)/6/r**2])   # log r, m/r^3, t, eta/r^2, B/r^2
    Pr=[]
    for n,(i,hi,lo) in enumerate(segs):
        if n==0: hi=x0
        def f(x,y):
            p,e,dpdx,_=E.eos(i,x);r2=np.exp(2*y[0]);z=y[1]*r2;A=4*pi*r2*e;P=4*pi*r2*p;s=z+P;F=1-2*z;g=s/F
            a=(A+P)/s;b=P/s;t=y[2];et=y[3]*r2;B=y[4]*r2;al=a*g;dd=1/F
            m0=2*al/3;n0=et*et/6;U=-s*t
            Dt=2*dd+t*(3-2*a-4*b+(2+a)*g-2*t)
            De=-et*et-3*et+al*(4+et)
            DB=(-2*t-2-2*et+2*al)*B+(1+g-U*g)*(m0+n0)+t*(m0-n0)/2
            return np.array([1.,A/r2-3*y[1],Dt,De/r2-2*y[3],DB/r2-2*y[4]])*(-dpdx/((e+p)*g))
        S=solve_ivp(f,(hi,lo),y,method='DOP853',rtol=rtol,atol=1e-14,dense_output=prof,
                    first_step=min(abs(hi-lo)/2,dp/dpdx/2) if n==0 else None)
        assert S.success
        xs=np.linspace(hi,lo,npt) if prof else S.t; Y=S.sol(xs) if prof else S.y
        p,e,_,cs=E.eos(i,xs);r2=np.exp(2*Y[0]);z=Y[1]*r2;eb=3*Y[1]/(4*pi);u=p/eb;q=e/eb;Z=z/(1-2*z)
        with np.errstate(divide='ignore',invalid='ignore'):
            w=np.where(u>0,(1+Z*(1+u)**2/(5*np.maximum(u,1e-300)))**(-1/12),0.);Ac=(Z*(1+u)+5*u/(1+u))/(1+6*w**12/5)
        Pr.append((w,q,Ac,z,np.broadcast_to(cs,w.shape)));y=S.y[:,-1]
        # t = -U/s is continuous since s is
    w,q,Ac,z,cs=[np.concatenate(v) for v in zip(*Pr)]
    r2=np.exp(2*y[0]);c=y[1]*r2;t=y[2];et=y[3]*r2;B=y[4]*r2;h,v=ext(c);D=v+c*t*h
    L=8*(2*c*(1-c)-(1-2*c)*c*t)/(15*c*c*D);I=et/((6+2*et)*c**3);Q=1+8*c**4/(5*D)*(36*B/et**2+1-t*(1+c))
    g=w<.9999;ok=(q[g]>=floorq(w[g])*(1-1e-9)).all() and (q[g]<=1+1e-9).all() and Ac.min()>=.125 and Ac.max()<=.5625
    return dict(L=L,I=I,Q=Q,C=c,M=c*sqrt(r2)*MU,Mu=c*sqrt(r2),R=sqrt(r2)*LU/1e5,w=w,q=q,A=Ac,z=z,cs=cs.max(),ok=bool(ok),margin=float((q-floorq(w)).min()))
def fits(L):
    s=(np.log(L)-5.5)/4
    return np.exp(2.39094+.98826*s+.20513*s**2-.02903*s**3),np.exp(1.55483+1.26403*s-.01657*s**2-.10051*s**3+.04952*s**4)
def Jlaw(): return Lin([0,.16,.34],[1,3.23,3.23+.18/.68],[1/.36,1/.68,1.])
def Rlaw():
    p=[.08*j for j in range(24)];e=[1.]
    for j in range(23): e.append(e[-1]+.08/(.017*(j+4)))
    return Lin(p,e,[1/(.017*(j+4)) for j in range(24)])
def lin(): return Lin([0.],[1.],[1.])
