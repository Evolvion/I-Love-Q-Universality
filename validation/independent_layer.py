"""Numerical cross-check of the layer certificates.

Read the proposed coefficients, reconstruct the material and integrate in
log-pressure by DOP853. Evolve raw metric fields, a second independent tide
and a proper-volume baryon integral. No use of the certificate library.
"""
from argparse import ArgumentParser
from math import exp, log, log1p, pi, sqrt
from pathlib import Path
import numpy as np
from numpy.polynomial import Chebyshev
from scipy.interpolate import BSpline
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

G=6.67430e-8
C=2.99792458e10
MSUN=G*1.98841e33/C**2/1e5   # km
ALPHA=5/19
BETA=5/14
ROOT=Path(__file__).resolve().parents[1]
FIELDS=('M','R','Lambda','Ibar','Qbar','hc','Mb','LambdaY')


def mantle(name):
    x,lp,gamma=(.038,34.384,3.005) if name=='SLy' else (.0095,34.669,2.909)
    gs=[1.58425,1.28733,.62223,1.35692,gamma]
    ks=[k*1e15**(g-1) for g,k in zip(gs,[6.8011e-9,1.06186e-6,53.2697,3.99874e-8])]
    ks.append(10**(lp-15+.3*gamma)/C**2)
    offsets=[1.]
    cut=[0.]
    for i in range(1,len(gs)):
        r=(ks[i-1]/ks[i])**(1/(gs[i]-gs[i-1]))
        pressure=ks[i]*r**gs[i]
        cut.append(pressure)
        offsets.append(offsets[i-1]+pressure/r*(1/(gs[i-1]-1)-1/(gs[i]-1)))
    r=(x*offsets[-1]/(ks[-1]*(1-x/(gamma-1))))**(1/(gamma-1))
    eo=ks[-1]*r**gamma/x
    unit=C/sqrt(4*pi*G*1.e15*eo)/1e5
    def state(j):
        a,k,g=offsets[j],ks[j],gs[j]
        def fun(p):
            e=a*(p*eo/k)**(1/g)/eo+p/(g-1)
            return e,(e+p)/(g*p)
        return fun
    # The low-pressure tail of the first polytrope is truncated only here,
    # after its enthalpy falls far below the imposed numerical tolerance.
    phases=[(max(cut[i]/eo,1e-55),state(i)) for i in range(4,-1,-1)]
    assert abs(phases[0][1](x)[0]-1)<2e-14
    return x,unit,phases


def central(x,A):
    c=11*A/(25-11*A)
    return x*((1.1-BETA*x)*c/((1-BETA*c)*x))**(19/14)


def bare(x):
    def law(p):
        e=(1.1-BETA*x)*(p/x)**ALPHA+BETA*p
        return e,ALPHA*(e+p)/p
    return law


def spline(data):
    width,tip,m=map(float,data[0].split())
    m=int(m)
    shifts=np.loadtxt(data[7:])
    assert shifts.shape in ((10,),(14,))
    n=len(shifts)//2
    groups=[]
    for j in range(2):
        knots,coeff,indices=[np.fromstring(x,sep=' ') for x in data[1+j*3:4+j*3]]
        assert (len(knots),len(coeff),len(indices))==(m-1,m,n)
        coeff[indices.astype(int)-1]+=shifts[j*n:(j+1)*n]
        z=BSpline(np.r_[0.,0.,0.,knots,1.,1.,1.],np.r_[0.,coeff,0.],2)
        dz=z.derivative()
        d=tip if j==0 else 0
        groups.append((np.r_[0.,knots],lambda u,z=z,dz=dz,d=d:(z(u)+d*(1-u),dz(u)-d)))
    return width,tip,groups


def polynomial(coeff):
    c=Chebyshev(coeff)
    dc=c.deriv()
    def corr(u):
        z=1-2*u
        return 4*u*(1-u)*c(z),4*z*c(z)-8*u*(1-u)*dc(z)
    return np.array([0.]),corr


def add_base(groups,base,width):
    """Superpose the optional fixed three-star spline on each polynomial."""
    data=iter(base.read_text().split())
    assert float(next(data))==width and float(next(data))==0
    result=[]
    for _,poly in groups:
        m=int(next(data))
        knots=np.array([float(next(data)) for _ in range(m-1)])
        coeff=np.array([float(next(data)) for _ in range(m)])
        spl=BSpline(np.r_[0.,0.,0.,knots,1.,1.,1.],np.r_[0.,coeff,0.],2)
        def combined(u,fn=poly,s=spl,ds=spl.derivative()):
            v,dv=fn(u)
            return v+s(u),dv+ds(u)
        result.append((np.r_[0.,knots],combined))
    assert next(data,None) is None
    return result


def build_core(x,centres,pc,path,width,split,support,chord,base):
    ref=bare(x)
    if path is None:
        return [(x,ref)],.1
    tip=0.
    jump=0.
    if width is None:
        width,tip,groups=spline(path.read_text().splitlines())
        assert len(centres)==2
        if chord:
            assert tip==0
            def excess(w):
                return ref(x*(1+w))[0]-1-100*x*w
            if width==0:
                width=brentq(excess,0.,.20,xtol=1.e-16)
            else:
                jump=excess(width)
                assert 0<jump<.1
            print('chord width and jump',width,jump)
        else:
            assert width>0
    else:
        assert not chord
        coeff=np.loadtxt(path)
        N=len(centres)-2
        k=len(coeff)-7-N*split
        assert k>0
        groups=[polynomial(coeff[:k])]
        for j in range(N):
            groups.append(polynomial(coeff[k+j*split:k+(j+1)*split]))
        groups.append(polynomial(coeff[-7:]))
        if base:
            groups=add_base(groups,base,width)
    top=x*(1+width)
    starts=[top]+centres[:-1]
    ends=centres.copy()
    ends[0]=x*((1+width)**(1/19)+support*((ends[0]/x)**(1/19)-
                                             (1+width)**(1/19)))**19
    def ramp(u):
        # u runs from zero to one across the entire layer. In particular
        # never subtract pressures differing by a part in 10^12.
        p=x*(1+width*(1-u))
        if chord:
            return p,1+jump+100*x*width*(1-u),100.,x*width
        e,k=ref(p)
        return p,e+tip-(.1+tip)*u,k+(.1+tip)/(x*width),x*width
    stages=[(x,ramp)]
    for j,(lo,hi) in enumerate(zip(starts,ends)):
        if lo>=pc: break
        a,b=(lo/x)**ALPHA,(hi/x)**ALPHA
        knots,corr=groups[j]
        def state(p,a=a,b=b,corr=corr):
            y=(p/x)**ALPHA
            d,d1=corr((y-a)/(b-a))
            e,k=ref(p)
            return e+d, k+d1*ALPHA*y/(p*(b-a))
        for knot in knots:
            stages.append((lo if knot==0 else x*(a+(b-a)*knot)**(19/5),state))
        if j==0 and support<1:
            stages.append((hi,ref))
    return list(reversed(stages)),jump


def integrate(stages,pc,unit,x,ref,rtol,jump):
    # Independent variable lambda=log(pc/p). Use a scaled radius squared X,
    # b=(m/r)/X, w, u=Dw/X, h_H/X, v_H/X², h_2/X, v_2/X², Y,
    # enthalpy lost and the normalized proper-volume integral N.
    eps,k=stages[0][1](pc)
    H=eps+pc
    U=eps/3+pc
    l0=2.e-11
    t=l0*pc/H
    X=2*t/U
    y=np.array([X,eps/3-k*H*t/5,1+.4*H*X,.8*H,1.,-U/2,0.,H/6,2.,t,X**1.5*H/3])
    start=l0
    ramp_at=None
    for index,(end,eos) in enumerate(stages):
        if index and stages[index-1][0]==x:
            # Hinderer derivative jumps. The Hartle fields are continuous.
            y[8]-=jump/(y[1]+x)
        is_ramp=end==x and not ref
        def rhs(lam,st):
            if is_ramp:
                p,e,k,dp=eos(lam)
            else:
                p=dp=pc*exp(-lam)
                e,k=eos(p)
            X,b,w,u,a,d,h,v,Y,t,nb=st
            f=1-2*X*b
            s=b+p
            H=e+p
            g=X*s/f
            j2=f*exp(-2*t)
            A=(e+3*p)/s-4-2*g
            mrot=2*H*w*w/(3*f)
            nrot=X*u*u/6
            scale=dp/(H*g)
            return np.array([
                2*X,e-3*b,X*u,-5*u+(H/f)*(4*w+X*u),
                A*a-2*d/s,-2*s*a/f-4*d,
                A*h-2*v/s+j2*(X*g*(mrot+nrot)+(mrot-nrot)/(2*s)),
                -2*s*h/f-4*v+j2*(1+g)*(mrot+nrot),
                -Y*Y-(Y*(1+X*(p-e))+X*(5*e+9*p+k*H)-6)/f+4*g*g,
                g,X**1.5*H*exp(t)/sqrt(f)
            ])*scale
        stop=log(pc/end)
        if end==x:ramp_at=unit*sqrt(y[0])
        assert stop>start
        interval=(0.,1.) if is_ramp else (start,stop)
        q=solve_ivp(rhs,interval,y,method='DOP853',rtol=rtol,atol=rtol*1e-3)
        if not q.success:raise RuntimeError(q.message)
        y=q.y[:,-1];start=stop
        if end==x:thickness=(unit*sqrt(y[0])-ramp_at)*1000
    X,b,w,u,a,d,h,v,Y,t,nb=y
    c=X*b;f=1-2*c
    xi=1/c-1;D=xi*xi-1;logratio=-log1p(-2*c)
    hk=1.5*D*logratio-3*xi+2*xi/D
    vk=6+2/D-3*xi*logratio
    hh=X*a;vh=X*X*d;hp=X*h;vp=X*X*v
    spin=X*f*exp(-2*t)*(X*u)**2/36
    det=hh*vk-vh*hk
    lam=8*(f*vh/c**2+2*(1-c)*hh/c)/(15*det)
    ibar=X*u/((6*w+2*X*u)*c**3)
    qbar=1+8*c**4*(hh*(vp+spin)-vh*(hp-(1+1/c)*spin))/(5*spin*det)
    k=2+2*c*(Y-1)-Y
    den=2*c*(6-3*Y+3*c*(5*Y-8))+4*c**3*(13-11*Y+c*(3*Y-2)+
        2*c*c*(1+Y))-3*f*f*k*logratio
    lam_y=16/15*f*f*k/den
    R=unit*sqrt(X)
    return np.array([R*c/MSUN,R,lam,ibar,qbar,t,unit*nb*exp(-t)/MSUN,lam_y]),thickness


def check(name,source,ac,width=None,split=0,support=1.,tol=2e-12,chord=False,base=None):
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    x,unit,outer=mantle(name)
    centres=[central(x,a) for a in ac]
    largest=0.
    print(name,source.name,'outputs',*FIELDS)
    for A,pc in zip(ac,centres):
        def run(path):
            core,jump=build_core(x,centres,pc,path,width,split,support,chord,base)
            return integrate(core+outer,pc,unit,x,path is None,tol,jump)
        sharp,_=run(None)
        smooth,thick=run(source)
        # SLy22 has five matching outputs. Central log enthalpy and baryon
        # mass are intentionally different. The second construction matches seven.
        n = 5 if source.name == 'SLy22.txt' else 7
        rel = smooth/sharp-1
        err=np.abs(rel[:n])
        if n == 5:
            print('changes in log enthalpy and baryon mass (ppm)', 1e6*rel[5:7])
        tide=max(abs(y[2]/y[7]-1) for y in [sharp,smooth])
        print('Ac',A,'reference',*(f'{a:.10g}' for a in sharp))
        print('layer m',f'{thick:.8g}',n,'matches, max rel discrepancy',f'{max(err):.3g}',
              'two tides',f'{tide:.3g}',flush=True)
        if not (np.all(sharp>0) and max(err)<2e-8 and tide<2e-8):
            raise ArithmeticError(f'{name} {A}: {err}, tide {tide}')
        largest=max(largest,max(err),tide)
    return largest


if __name__=='__main__':
    args=ArgumentParser(description=__doc__)
    args.add_argument('family',choices=['H4','SLy'])
    args.add_argument('witness',type=Path)
    args.add_argument('--width',type=float,help='Chebyshev law only. Omit for a spline.')
    args.add_argument('--chord',action='store_true',help='Use the saturated affine layer.')
    args.add_argument('--centres',type=float,nargs='+')
    args.add_argument('--split',type=int,default=0)
    args.add_argument('--base',type=Path,help='Optional multi-star fixed spline')
    args.add_argument('--support',type=float,default=1.)
    args.add_argument('--tol',type=float,default=2e-12)
    opt=args.parse_args()
    default=[.312,.56] if opt.family=='SLy' else [.222,.36]
    check(opt.family,opt.witness,opt.centres or default,opt.width,opt.split,opt.support,opt.tol,opt.chord,opt.base)
