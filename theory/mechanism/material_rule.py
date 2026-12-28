"""Exact material test for the one-sided class. Run with Python 3 and assertions enabled."""
from fractions import Fraction as R
from math import comb
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from sign import Poly
from endpoint import prove,x
from eos import panel,signs,slices,w,y,W,P,base

# Controls of quartic polynomials in Bernstein form, divided by 100000.
EDGES=(R(0),R(1,40),R(2,25),R(1,4),R(1,2),R(1))
LOW=(25243,23026,22164,21465,21059,20165,20284,20431,20566,21006,21432,21348,21282,
     21215,20340,19620,18928,17569,16710,16901,16752)
HIGH=(32478,32142,31830,31708,31656,31565,31830,32212,32907,35017,37767,38652,39438,
      40427,40383,40493,40511,40549,40537,40568,40580)
Xu=R(48,10000)

def controls(core):
    return ((4,(1+34*y)*(25+12*y-25*y*y),25*(1+40*y)) if core else (9,1+9*w**4,Poly(1))), (0,Poly(1),Poly(1))

def contact(k,m,n,ga,de):
    return signs(k,m*(1+de*W),n,ga)[0]

def row(v,i):
    return sum(comb(4,j)*v[4*i+j]*x**j*(1-x)**(4-j) for j in range(5))/100000

def main():
    if not __debug__: raise RuntimeError("Enable assertions")
    assert R(LOW[0],100000) < R(25,99) < R(25,77) < R(HIGH[0],100000)
    assert 12500<min(LOW) and max(HIGH)<42000 and all(a<b for a,b in zip(LOW,HIGH))
    assert R(4,5)**4*R(39,5)/9>R(1,3) and 1-R(4,5)**12>R(9,10)
    assert R(3,4)**9*(1+9*R(3,4)**4)<R(3,4)**4*R(19,22)*R(423,400)
    ntest=ncoeff=depth=0
    def check(v,ctr=False):
        nonlocal ntest,ncoeff,depth
        n,d=prove(v,ctr)
        ntest+=1; ncoeff+=n; depth=max(depth,d)
    for i,(l,h) in enumerate(zip(EDGES,EDGES[1:])):
        core=h<=R(1,4)
        for k,m,n in ([(4,1+34*y,1+40*y),(0,Poly(1),Poly(1))] if core else controls(core)):
            _,da,dy=signs(k,m,n,R(1))
            for s,U in [(1,LOW),(-1,HIGH)]:
                A=row(U,i)
                def sub(p):
                    v=Poly()
                    for a in reversed(panel(p,l,h)): v=v*A+a
                    return v
                check(s*((h-l)*A*sub(da)-A.partial('x')*sub(dy)),i==0)
        k,m,n=controls(core)[0]
        if core:
            # At q=q_*, u/q > Xu. Use alpha/(1-alpha) >= alpha.
            check(row(LOW,i)*panel(base*P*n,l,h)[0]-panel(25*Xu*w**k*m,l,h)[0])
        # Every allowed lambda. Quadratic contact polynomial in lambda.
        for ga,dmax in [(R(57,20),R(0)),(R(31,10),R(2,25)),(R(77,20),R(1,5))]:
            if not core: ga=R(67,50)
            f=contact(k,m,n,ga,0)
            g=contact(k,m,n,ga,dmax)
            mid=2*contact(k,m,n,ga,dmax/2)-(f+g)/2
            for form in (f,mid,g):
                for v in slices(panel(form,l,h),R(1,8),R(21,50)):
                    check(v,i==0)
        check(panel(n-m*w**k*(1+W/5),l,h)[0],i==0)
    print("PASS",ntest,"signs,",ncoeff,"positive rational coefficients, depth",depth)
if __name__=="__main__":main()
