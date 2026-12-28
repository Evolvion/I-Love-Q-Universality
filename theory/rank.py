"""Exact controllability calculation about a smooth fluid centre.

Only rational arithmetic. Jets through order four suffice after the column
operations below. See RANK.md, CATALOGUE.md and BARYONS.md.
"""
from functools import lru_cache
from fractions import Fraction as F
from sign import Poly, var

NCOEF = 5
p0,k,h,cubic,quartic = (var(x) for x in 'pkhwu')
s0 = p0+F(1,3)


class Jet:
    """Truncated series through x^4, coefficients in Q[p,k,h,w,u]."""
    def __init__(self,x=0):
        if isinstance(x,Jet):
            self.c=x.c
        elif isinstance(x,(tuple,list)):
            self.c=[Poly(a) for a in x]
        else:
            self.c=[Poly(x)]+[Poly()]*(NCOEF-1)
        assert len(self.c)==NCOEF

    def __add__(self,x):
        if isinstance(x,Dual):
            return NotImplemented
        return Jet([a+b for a,b in zip(self.c,Jet(x).c)])

    __radd__=__add__

    def __neg__(self):
        return Jet([-v for v in self.c])

    def __sub__(self,x):
        return self+(-x)

    def __rsub__(self,x):
        return -self+x

    def __mul__(self,x):
        if isinstance(x,Dual):
            return NotImplemented
        b=Jet(x).c
        return Jet([sum(self.c[j]*b[i-j] for j in range(i+1)) for i in range(NCOEF)])

    __rmul__=__mul__

    def inverse(self):
        assert self.c[0]==Poly(1)
        out=[Poly(1)]
        for i in range(1,NCOEF):
            out.append(-sum(self.c[j]*out[i-j] for j in range(1,i+1)))
        return Jet(out)

    def D(self):
        return Jet([v*(2*i) for i,v in enumerate(self.c)])


class Dual:
    """One exact first derivative over the series ring."""
    def __init__(self,x=0,d=0):
        if isinstance(x,Dual):
            self.v,self.d=x.v,x.d
        else:
            self.v,self.d=Jet(x),Jet(d)

    def __add__(self,x):
        x=Dual(x)
        return Dual(self.v+x.v,self.d+x.d)

    __radd__=__add__

    def __neg__(self):
        return Dual(-self.v,-self.d)

    def __sub__(self,x):
        return self+(-x)

    def __rsub__(self,x):
        return -self+x

    def __mul__(self,x):
        x=Dual(x)
        return Dual(self.v*x.v,self.v*x.d+self.d*x.v)

    __rmul__=__mul__

    def inverse(self):
        i=self.v.inverse()
        return Dual(i,-i*i*self.d)


def density(p):
    return p*k+p*p*(h*s0)+p*p*p*(cubic*s0*s0)+p*p*p*p*(quartic*s0**3)


def field(state,control=0,open_loop=None):
    """The scaled field in RANK.md, with enthalpy drop and normalized baryon number."""
    m,p,v,e,L,_drop,n=state
    x=Jet([0,1]+[0]*(NCOEF-2))
    S=1+m+p
    inv_s=S.inverse()
    f_inv=(1-2*x*(F(1,3)+m*s0)).inverse()
    g=x*S*s0*f_inv
    delta=density(p) if open_loop is None else open_loop
    delta=delta+control
    dens=(delta+p)*s0+(1+p0)
    al=dens*f_inv
    Y=(1+delta+p-2*m-2*v)*inv_s-2*g
    b=al*F(2,3)
    d=x*e*e*F(1,6)
    return [delta-3*m, -x*al*S, -2*S*f_inv-v*(Y+2),
            -x*e*e-5*e+al*(4+x*e),
            (2*v*inv_s-4-2*x*e+2*x*al)*L+(1+g-x*v*s0*g)*(b+d)
            -v*inv_s*(b-d)*F(1,2),g,dens-(3+x*al)*n]


def centre():
    y=[Jet(x) for x in (0,0,F(-1,2),4*(1+p0)/5,(1+p0)/6,0,(1+p0)/3)]
    for n in range(1,NCOEF):
        for j in (1,0,2,3,4,5,6):
            y[j].c[n]=field(y)[j].c[n]/(2*n+(3,0,5,5,5,0,3)[j])
    assert all(v.D().c==r.c for v,r in zip(y,field(y)))
    return y


def leading(feedback=False):
    state=centre()
    p=state[1]
    fixed=None if feedback else density(p)
    columns=[]
    for j in range(8):
        w=[Dual(v,int(i==j)) for i,v in enumerate(state)]
        response=field(w,Dual(0,int(j==7)),fixed)
        columns.append([f.d for f in response])
    vectors=[columns.pop()]
    for _ in range(6):
        prev=vectors[-1]
        vectors.append([prev[i].D()-sum(columns[j][i]*prev[j] for j in range(7)) for i in range(7)])
    # Column j is the input acted on by the first j monic factors.
    for pos,root in enumerate([3,5,2,7,4,9]):
        for j in reversed(range(pos+1,7)):
            vectors[j]=[vectors[j][i]-root*vectors[j-1][i] for i in range(7)]
    # The discarded jets affect none of the next two degrees.
    cuts=[0,0,1,1,2,2,3]
    assert all(not any(x.c[:cuts[j]]) for j in range(7) for x in vectors[j])
    @lru_cache(None)
    def det(rows):
        if not rows:
            return Poly(1), Poly()
        j=len(rows)-1
        val=[Poly(),Poly()]
        for i,row in enumerate(rows):
            u=det(rows[:i]+rows[i+1:])
            a=vectors[j][row].c[cuts[j]:]
            sgn=(-1)**(j+i)
            val[0]+=sgn*a[0]*u[0]
            val[1]+=sgn*(a[1]*u[0]+a[0]*u[1])
        return val

    d5,d6,d7=[det(tuple(range(m))) for m in (5,6,7)]
    assert not d7[0]
    assert all('u' not in term for term in d7[1])
    return d5[0],d6[0],d7[1]


TABLE=(
    (28810,187245,398175,300105,40365),
    (7414,58083,140525,135657,45801),
    (840,8980,28000,34170,14310),
    (1050,11375,44800,80150,66150,20475),
)


def material_sign():
    """Exhaustive polynomial identity for constant adiabatic index at the centre."""
    p,g=p0,var("g")
    A=14405+72015*p+91065*p**2+13455*p**3
    B=(1+p)*(3707+19774*p+15267*p**2)
    C=10*(1+p)*(42+344*p+477*p**2)
    D=175*(1+p)**2*(1+3*p)*(3+13*p)
    for row,q in zip(TABLE,(A,B,C,D)):
        assert sum(a*p**i for i,a in enumerate(row))==(2+3*p)*q
    # Substitute k=(1+p)/(g*p), h=(1+p-g)/(2*g**2*p**2).
    num=2*g**2*p**2*A+2*g*p*(1+p)*B+2*(1+p)**2*C+(1+p-g)*D
    lower=28810*g**2*p**2-525*g+1365
    assert min((num-lower).values())>0
    assert 4*28810*1365 > (20*525)**2
    assert F(11,189)>F(1,20)
    print("PASS  central polytrope, p >= 1/20 and any positive index.")


def number_sign(seven):
    """Certify -c^6 [x^10] det7 > 0 on c in [1/18,1], 0 < 1/Gamma <= 1."""
    c,u=p0,var("g")
    P=Poly()
    for mon,b in seven.items():
        assert set(mon)<=set("pkhw")
        r,s,t=(mon.count(a) for a in "khw")
        power=mon.count("p")+6-r-2*s-3*t
        assert power>=0
        # Central coefficients multiplied by c, c^2 and c^3 respectively.
        P-=b*c**power*((1+c)*u)**r*(u*((1+c)*u-1)/2)**s*(u*((1+c)*u-1)*(u-2)/6)**t
    assert P.degrees("pg")== (19,6)
    for i,j in [(F(0),F(1,4)),(F(1,4),F(1,2)),(F(1,2),F(1))]:
        Q=P.sub(p=F(1,18)+F(17,18)*c,g=i+(j-i)*u)
        coeff=[v for _,v in Q.bernstein("pg",(19,6))]
        assert len(coeff)==140 and min(coeff)>F(1,2500)
        print(f"PASS  1/Gamma in [{i}, {j}], 140 coefficients. Minimum {min(coeff)}")
    return P


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    expected=Poly()
    for mon,row in zip((1,k,k*k,h),TABLE):
        assert min(row)>0
        expected+=mon*sum(c*p0**i for i,c in enumerate(row))
    expected*=s0**2*F(128,1575)
    five,six,seven=leading()
    assert (five,six,seven)==leading(True)
    assert five==expected
    assert (3*p0+2)*six==18*(5+k)*(1+p0)*s0*s0*expected
    print("Exact ranks five and six verified. Six-output coefficient is 18(5+k)(1+p)(p+1/3)^2/(3p+2) times the five-output coefficient.")
    print("Both density controls give the same leading determinant.")
    print("For five variables, terms below x^4 vanish. The x^4 coefficient is (p+1/3)^2 * 128/1575 times")
    for label,row in zip(("1","k","k^2","h"),TABLE):
        print(label," ".join(str(a) for a in row))
    print("PASS  five- and six-variable leaders positive for p>=0, k>=0 and h>=0.")
    material_sign()
    number_sign(seven)


if __name__=="__main__":
    main()
