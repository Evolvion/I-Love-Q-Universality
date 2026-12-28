"""Different independent variable and response representation for selected extrema."""
from math import ceil, exp, expm1, log, log1p

def projected(row):
    # h = enthalpy lost since the centre. On each phase H=epsilon+p is exponential in h.
    ko,ki,pc,f,j,w = [float(row[k]) for k in ('ko','ki','pc','f','jump','width')]
    pt,dp = f*pc, w*min(f,1-f)*pc
    eps_in = (1+ko*pt)*(1+j)
    # From the centre outward, list pressure endpoints, d epsilon / dp and density at entry.
    if f:
        layers = [(pc,pt+dp,ki,eps_in+ki*(pc-pt))]
        if dp:
            layers += [(pt+dp,pt-dp,(ki+ko)/2+(eps_in-1-ko*pt)/(2*dp),eps_in+ki*dp)]
        layers += [(pt-dp,0,ko,1+ko*(pt-dp))]
    else:
        layers = [(pc,0,ko,1+ko*pc)]
    ec=layers[0][3]
    x=pc/ec
    h0=1.e-10
    z=2*h0/(1+3*x)
    state=(z,ec-.6*ki*(ec+pc)*h0,.5,2.4*z*(1+x),.5*z*(1+x))
    def add(a,b,h):
        return tuple(v+h*q for v,q in zip(a,b))
    hstart=0.
    for pi,po,k,ei in layers:
        H=ei+pi
        hend=hstart-log1p((1+k)*(po-pi)/H)/(1+k)
        def rhs(logh,Y):
            z,mean,t,eta,B=Y
            h=exp(logh)
            dp=H*expm1(-(1+k)*(h-hstart))/(1+k)
            p,e=pi+dp,ei+k*dp
            if not (0<e<=mean and 0<z<.5):
                raise ValueError('invalid background')
            u,q=p/mean,e/mean
            s=z*(1+3*u)
            d=1/(1-2*z)
            g=d*s
            a,b=3*(q+u)/(1+3*u),3*u/(1+3*u)
            alpha=a*g
            m,n=2*alpha/3,eta*eta/6
            dt=2*d+t*(3-2*a-4*b+(2+a)*g-2*t)
            de=-eta*eta-3*eta+alpha*(4+eta)
            db=(-2*t-2-2*eta+2*alpha)*B+(1+g+t*s*g)*(m+n)+t*(m-n)/2
            return tuple(h*v/g for v in (z*(3*q-1),3*(e-mean),dt,de,db))
        left=log(max(h0,hstart))
        delta=log(hend)-left
        n=max(350,ceil(delta/.0025))
        step=delta/n
        for count in range(n):
            l=left+count*step
            a=rhs(l,state)
            b=rhs(l+step/2,add(state,a,step/2))
            c=rhs(l+step/2,add(state,b,step/2))
            d=rhs(l+step,add(state,c,step))
            state=tuple(v+step*(s+2*t+2*u+w)/6 for v,s,t,u,w in zip(state,a,b,c,d))
        hstart=hend
    c,_,t,e,B=state
    X=1/c-1
    hk=(1-1/X**2)*sum((j-1)*(j+1)/(j+2)*X**-j for j in range(3,141,2))
    vk=sum(2*(j-1)/(j+2)*X**(-j-1) for j in range(3,141,2))
    D=vk+c*t*hk
    return {'C':c,'Lambda':8*(2*(1-c)-(1-2*c)*t)/(15*c*D),
            'I':e/((6+2*e)*c**3),'Q':1+8*c**4*(36*B/e**2+1-t*(1+c))/(5*D)}
