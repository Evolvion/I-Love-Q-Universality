"""Direct order-10 exact check of the rank determinant, using the t and Nbar variables.
No column operations or dual numbers. Includes density feedback. Compare only at the end.
"""
from fractions import Fraction as Q
from rank import leading
D=10

class V:
    def __init__(self,a=0):
        self.c=a[:] if isinstance(a,list) else [Q(a)]+[Q(0)]*D
    def __getitem__(self,k): return self.c[k]
    def __neg__(self): return V([-w for w in self.c])
    def __add__(self,a):
        if not isinstance(a,V):return V([self.c[0]+a]+self.c[1:])
        return V([u+v for u,v in zip(self.c,a.c)])
    __radd__=__add__
    def __sub__(self,a): return self+(-a)
    def __rsub__(self,a): return -self+a
    def __mul__(self,a):
        if not isinstance(a,V):return V([a*w for w in self.c])
        out=[Q(0)]*(D+1)
        for i,u in enumerate(self.c):
            if not u:continue
            for j,v in enumerate(a.c[:D+1-i]):
                if v:out[i+j]+=u*v
        return V(out)
    __rmul__=__mul__
    def inv(self):
        y=[1/self.c[0]]
        for k in range(1,D+1):y.append(-sum(y[j]*self[k-j] for j in range(k))/self.c[0])
        return V(y)
    def dot(self):return V([2*i*y for i,y in enumerate(self.c)])
    def omit(self,k):return V([Q(0)]*k+self.c[:D+1-k])

x=V([Q(0),Q(1)]+[Q(0)]*(D-1))
def eval_model(y,coeff,variation=None,u=0):
    m,p,t,e,l,h,n=y # z/x, p, t, eta/x, B/x, Hdrop, Nbar
    c=coeff[0]
    rho=V(0)
    slope=V(0)
    for i in range(len(coeff)-1,0,-1):
        rho=coeff[i]+rho*(p-c)
        slope=i*coeff[i]+slope*(p-c)
    rho=1+rho*(p-c)
    f=(1-2*x*m).inv()
    S=m+p
    H=rho+p
    a=H*f
    g=x*S*f
    q=(rho+3*p)*S.inv()
    T=(4*a+x*e*e)*Q(1,6)
    W=(4*a-x*e*e)*Q(1,6)
    b=1+g*(1+x*t*S)
    z=-2*t-4+2*x*(a-e)
    if variation is None:
        return [rho-3*m,-g*H,2*f+t*(3-2*t+2*g+x*a-2*q),-e*(5+x*e)+a*(4+x*e),z*l+b*T+Q(1,2)*t*W,g,H-(3+x*a)*n]
    dm,dp,dt,de,dl,dh,dn=variation
    drho=dp*slope+u
    df=2*x*f*f*dm
    dS=dm+dp
    dH=drho+dp
    da=dH*f+H*df
    dg=x*(dS*f+S*df)
    dq=(drho+3*dp-q*dS)*S.inv()
    dT=(4*da+2*x*e*de)*Q(1,6)
    dW=(4*da-2*x*e*de)*Q(1,6)
    db=dg*(1+x*t*S)+g*x*(dt*S+t*dS)
    dz=-2*dt+2*x*(da-de)
    return [drho-3*dm, -g*dH-dg*H, 2*df+dt*(3-4*t+2*g+x*a-2*q)+t*(2*dg+x*da-2*dq), de*(-5-2*x*e+x*a)+da*(4+x*e), z*dl+dz*l+db*T+b*dT+Q(1,2)*(dt*W+t*dW),dg,dH-(3+x*a)*dn-x*da*n]
def det(A):
    # Direct Laplace sum, eliminating equal minors through memoization
    memo={():V(1)}
    def sub(I):
        if I not in memo:
            memo[I]=sum(((-1)**(len(I)+i-1))*A[len(I)-1][j]*sub(I[:i]+I[i+1:]) for i,j in enumerate(I))
        return memo[I]
    return sub(tuple(range(7)))
def verify(coeff):
    c=coeff[0]
    s0=c+Q(1,3)
    y=list(map(V,[Q(1,3),c,Q(1,2),Q(4,5)*(1+c),(1+c)/6,0,(1+c)/3]))
    order=[1,0,2,3,4,5,6]
    J0=[eval_model(y,coeff,[int(j==i) for j in range(7)]) for i in range(7)]
    for k,i in enumerate(order): assert all(J0[j][i][0]==0 for j in order[k+1:])
    for d in range(1,D+1):
        base=eval_model(y,coeff)
        for k,i in enumerate(order):
            y[i].c[d]=(base[i][d]+sum(J0[j][i][0]*y[j][d] for j in order[:k]))/(2*d-J0[i][i][0])
    assert all(v.dot().c==r.c for v,r in zip(y,eval_model(y,coeff)))
    A=[eval_model(y,coeff,[0]*7,1)]
    for i in range(6):
        w=A[-1]
        A.append([a.dot()-b for a,b in zip(w,eval_model(y,coeff,w))])
    fac=det(A)
    assert not any(fac.c[:10])
    computed=-s0**5*fac[10]
    # Compare the direct determinant with the scaled v computation.
    vals=dict(zip('pkhwu',coeff))
    expected=Q(0)
    for label,v in radial.items():
        term=Q(v)
        for k in label:term*=vals[k]
        expected+=term
    print(coeff[:4],computed,float(computed),expected==computed)
    assert computed==expected and computed
def constant(c,t):
    result=[c,(1+c)*t/c]
    for j in range(2,12):
        result.append(t*((1+c)*t-1)/(2*c*c) if j==2 else result[-1]*(t-j+1)/(j*c))
    return result
if not __debug__:
    raise RuntimeError("Enable assertions")
radial=leading()[2]
for coeff in [list(map(Q,[Q(2,7),2,-1,3,-4,8,-12,2,-1,-1,9,6])),constant(Q(1,18),Q(1,4)),constant(Q(1,9),Q(5,19)),constant(Q(1),Q(1))]:
    verify(coeff)
