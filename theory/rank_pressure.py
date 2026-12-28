"""Separate polynomial calculation in the rescaled pressure variable of BARYONS.md.

Compute all three leading determinants before importing the radial calculation
for a final comparison. Uses the SymPy polynomial ring over QQ.
"""
from sympy import QQ
from sympy.polys.rings import ring
R=QQ
D=5
CUTS=(0,0,0,1,1,2,2)

class Series:
    def __init__(self,a=0):
        self.c=a if isinstance(a,list) else [a]+[0]*D
    def __getitem__(self,k):
        return self.c[k]
    def __add__(self,o):
        if not isinstance(o,Series):return Series([self[0]+o]+self.c[1:])
        return Series([x+y for x,y in zip(self.c,o.c)])
    __radd__=__add__
    def __neg__(self):
        return Series([-v for v in self.c])
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return -self+o
    def __mul__(self,o):
        if not isinstance(o,Series):return Series([v*o for v in self.c])
        return Series([sum(self[i]*o[k-i] for i in range(k+1)) for k in range(D+1)])
    __rmul__=__mul__
    def __truediv__(self,o):
        if not isinstance(o,Series):return self*(R(1)/o)
        r=[]
        for k in range(D+1):
            r.append((self[k]-sum(r[i]*o[k-i] for i in range(k)))*R(1)/o[0])
        return Series(r)
    def __rtruediv__(self,o):return Series(o)/self
    def dot(self):return Series([i*v for i,v in enumerate(self.c)])

class Jet:
    def __init__(self,v,g=0):
        self.v,self.g=v,g
    def __add__(self,o):
        if not isinstance(o,Jet):return Jet(self.v+o,self.g)
        return Jet(self.v+o.v,self.g+o.g)
    __radd__=__add__
    def __neg__(self):return Jet(-self.v,-self.g)
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return -self+o
    def __mul__(self,o):
        if not isinstance(o,Jet):return Jet(self.v*o,self.g*o)
        return Jet(self.v*o.v,self.g*o.v+self.v*o.g)
    __rmul__=__mul__
    def __truediv__(self,o):
        if not isinstance(o,Jet):return Jet(self.v/o,self.g/o)
        v=self.v/o.v
        return Jet(v,(self.g-v*o.g)/o.v)
    def __rtruediv__(self,o):return Jet(o)/self


def F(s,C,Y,delta):
    """Pressure flow. delta=(epsilon-1)/[(1+C)(C+1/3)], C=p_c/epsilon_c."""
    S,h,t,e,b,hd,N=Y
    x=s*S
    w=C+R(1,3)
    z=R(1,3)+h*w
    f=1-2*x*z
    hn=1+w*(delta-s/2)
    un=1+h-s*(1+C)/2
    H=hn*(1+C)
    U=un*w
    K=f/(2*S*hn*un)
    g=x*U/f
    a=H/f
    return [(2*K-1)*S,K*((1+C)*delta-3*h),
            K*(2/f+t*(3-2*t+x*(2*U+H)/f-2*(3+(1+C)*(delta-3*s/2))/un)),
            K*(-e*(5+x*e)+a*(4+x*e)),
            K*((-2*t-4+2*x*(a-e))*b+((1+g*(1+t*x*U))*(4*a+x*e*e)+t*(4*a-x*e*e)/2)/6),
            s*w/(2*hn),K*(a-(3+2*g-x*a)*N)]

def jac(s,c,y,r):
    out=[]
    for i in range(8):
        vec=[Jet(a,Series(int(i==j))) for j,a in enumerate(y+[r])]
        out.append([f.g for f in F(Jet(s),Jet(Series(c)),vec[:7],vec[7])])
    return out

def columns(c,terms):
    delta=Series(terms)
    y=list(map(Series,[R(1),R(0),R(1,2),4*(1+c)/5,(1+c)/6,0,(1+c)/3]))
    s=Series([0,1]+[0]*(D-1))
    J=jac(s,c,y,delta)
    order=(1,0,2,3,4,5,6)
    for k,i in enumerate(order):
        assert all(J[j][i][0]==0 for j in order[k+1:])
    for n in range(1,D+1):
        f=F(s,c,y,delta)
        for k,i in enumerate(order):
            y[i].c[n]=(f[i][n]+sum(J[j][i][0]*y[j][n] for j in order[:k]))/(n-J[i][i][0])
    assert all(f.c==v.dot().c for f,v in zip(F(s,c,y,delta),y))
    J=jac(s,c,y,delta)
    b=J.pop()
    mat=[b]
    # Subtract constants times earlier columns for exact elimination.
    for val in (R(1),R(3,2),R(5,2),R(7,2),R(2),R(9,2)):
        b=[r.dot()-val*r-sum(J[j][i]*b[j] for j in range(7)) for i,r in enumerate(b)]
        mat.append(b)

    for col,d in zip(mat,CUTS):
        for a in col:
            assert all(not x for x in a.c[:d])

    return mat


def det(mat,n):
    # After removing the indicated powers of s, terms up to degree three
    # suffice. Use the subset expansion over the columns in their given order.
    sums={0: [R(1),0,0,0]}
    for row,cut in zip(mat[:n],CUTS):
        dest={}
        for mask,a in sums.items():
            for col in range(n):
                if mask&(1<<col):continue
                k=mask|(1<<col)
                sign=-1 if (mask>>col).bit_count()%2 else 1
                v=dest.setdefault(k,[0,0,0,0])
                for i in range(4):
                    v[i]+=sign*sum(a[i-j]*row[col][cut+j] for j in range(i+1))
        sums=dest
    result=sums[(1<<n)-1]
    pos={5:3,6:5,7:9}[n]-sum(CUTS[:n])
    assert not any(result[:pos]) and result[pos]
    return result[pos]


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    K,c,d,b,h,j,l=ring("c,d,b,h,j,l",QQ)
    mat=columns(c,[K.zero,d,b,h,j,l])
    pressure=[det(mat,n) for n in (5,6,7)]

    # Compare in a fresh ring where (k,H,J) denote the physical pressure
    # coefficients relative to central energy density. The last two
    # coefficients of the pressure chart must have cancelled.
    T,q,k,H,J=ring("c,k,H,J",QQ)
    A=(1+q)*(q+R(1,3))
    mapping=[q,-k/2,H*A/4,-J*A**2/8]
    from rank import leading
    for n,deriv,radial in zip((5,6,7),pressure,leading()):
        left=T.zero
        for powers,val in deriv.items():
            assert not powers[4] and not powers[5]
            term=T(val)
            for x,i in zip(mapping,powers):
                term*=x**i
            left+=term
        right=T.zero
        for mon,val in radial.items():
            term=T(R(val.numerator,val.denominator))
            for x in mon:
                term*=dict(p=q,k=k,h=H,w=J)[x]
            right+=term
        assert left*2**(n*(n+1)//2-1)==right*(1+q)**(n-1)
        print(f"PASS  pressure and radius constructions agree for n={n}, {len(left)} monomials")


if __name__=="__main__":
    main()
