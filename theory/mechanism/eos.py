"""EOS-only sufficient condition for the profile theorem. Run with assertions enabled."""
from fractions import Fraction as R
from math import comb
from itertools import zip_longest
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from sign import Poly, var
from endpoint import prove,x

# Rational coefficients in the Bernstein basis. Endpoints are shared between panels.
EDGES=(R(0),R(3,100),R(1,10),R(1,4),R(1,2),R(1))
LOW=(99996,91055,89091,86832,85717,83116,84464,84813,85478,86905,88198,88121,87828)
HIGH=(100002,100029,99113,98674,98679,98765,101096,104219,107058,113325,118041,
       119527,120624,122204,120471,120281,119925,119213,119515,119589,119729)
w,A=var('w'),var('A')
y=1-w
P=w**12
W=1-P
base=5+6*P
U=A*base/5
alpha=P*U/5
Z=U*W*(1-alpha)

def faces(core):
    if core:
        return ((4,(1+34*y)*(25+6*y),25*(1+40*y)),(2,100-69*y,Poly(100)))
    return ((9,1+9*w**4,Poly(1)),(7,Poly(7),Poly(2)))

def signs(k,m,n,Gamma):
    r=w**(12-k)
    b=m*w**k
    E=m*(1-alpha)+n*U*r/5
    G=(3*b-n)*(1+2*Z)
    J=5*W*(1+2*alpha)*E-3*r*(n-b)
    F=r*G+(1-2*alpha)*J
    d=k*m*n+w*(m.partial('w')*n-n.partial('w')*m)
    Q=Gamma*(1-alpha)*(36*r*m*n*(n-b)+d*W*F)-60*n*W*(1+2*alpha)*E**2
    DA=12*w**(11-k)*(base*(W*G-(1+U*(1-2*P)/5)*w**k*J)+6*W*F*w**k)
    return Q,DA,base*W*F

def panel(p,l,h):
    # Polynomial in A, with coefficients in the local coordinate x, w=1-l-(h-l)x.
    da,dw=p.degrees('Aw')
    powers=[Poly(1)]
    for i in range(dw): powers.append(powers[-1]*(1-l-(h-l)*x))
    out=[Poly() for _ in range(da+1)]
    for key,c in p.items():
        out[key.count('A')]+=c*powers[key.count('w')]
    return out

def slices(q,l,h,S=1):
    # Bernstein slices in A/S, with each slice an exact univariate power polynomial.
    N=len(q)-1
    H=[Poly() for _ in range(N+1)]
    power=Poly(1)
    for i,v in enumerate(q):
        term=power*v
        for j in range(i+1):
            H[j]+=comb(i,j)*l**(i-j)*(h-l)**j*term
        power=power*S
    for j in range(N+1):
        yield sum(R(comb(j,i),comb(N,i))*H[i] for i in range(j+1))

def check():
    if not __debug__: raise RuntimeError('Enable assertions')
    assert len(LOW)==13 and len(HIGH)==21
    assert LOW[0]<100000<HIGH[0] and all(0<l<h for l,h in zip(LOW,HIGH))
    Xc=lambda a: 11*a/(25-11*a)
    xmin,xmax=Xc(R(18,100)),Xc(R(475,1000))
    assert (xmin,xmax)==(R(99,1151),R(209,791))
    assert 1+xmax < R(67,50)
    assert R(41,10)*xmax/(1+xmax)==R(8569,10000)
    assert R(269,100)<12*(1+3*xmin)/R(41,10)
    assert 12*(1+3*xmax)/3<R(976,100)
    # The two-power example joins strictly within the transition band.
    assert R(175,10000)*R(285,1000)<R(1,200)<R(198,10000)*R(253,1000)
    assert R(3,2)*(1+R(1,200)) < R(17,10) and 3*(1+xmax)<R(41,10)
    def seam(face):
        k,m,n=face
        val=lambda f: sum(c*R(3,4)**len(i) for i,c in f.items())
        return val(m)*R(3,4)**k/val(n)
    a,b=map(seam,faces(True))
    c,d=map(seam,faces(False))
    assert 0<c<a<b<d<1
    groups={}
    def verify(name,seq,centre):
        groups.setdefault(name[0],[]).extend(prove(q,centre) for q in seq)
    for core in (True,False):
        for side,face in enumerate(faces(core)):
            k,m,n=face
            Gamma=(R(3),R(41,10))[side] if core else (R(67,50),R(17,10))[side]
            Q,DA,Dy=signs(k,m,n,Gamma)
            sgn=1-2*side
            l,h=(0,R(1,4)) if core else (R(1,4),1)
            verify(('density',core,side),slices(panel(sgn*Q,l,h),R(1,8),R(9,16)),core)
            for i,(l,h) in enumerate(zip(EDGES,EDGES[1:])):
                if core!=(h<=R(1,4)): continue
                pa,py=panel(DA,l,h),panel(Dy,l,h)
                for j,row in enumerate((LOW,HIGH)):
                    if j==0 and not core: continue
                    b=sum(comb(4,r)*row[i*4+r]*x**r*(1-x)**(4-r) for r in range(5))/100000
                    res=[(1-2*j)*((h-l)*b*q-b.partial('x')*d)
                         for q,d in zip_longest(pa,py,fillvalue=0)]
                    verify(('ratio',i,j,side),slices(res,R(18,100),R(475,1000),b),i==0)
                    if j==side and side==int(not core):
                        threshold=(R(198,10000),R(175,10000))[side]
                        af=0 if core else R(9,16)*P*base/25
                        z=b*panel(w**(12-k)*base*n,l,h)[0]-panel(25*threshold*m*(1-af),l,h)[0]
                        verify(('cut',i),[sgn*z],False)
    for name,totals in groups.items():
        print(name,len(totals),"slices",sum(n for n,depth in totals),"positive coefficients,",
              "maximum depth",max(depth for n,depth in totals))
    print("PASS")
if __name__=='__main__': check()
