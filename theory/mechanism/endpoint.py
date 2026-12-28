"""Exact endpoint barriers for the one-percent profile theorem. Standard Python."""
from fractions import Fraction as R
from math import comb, lcm
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sign import Poly, var

# Bernstein coefficients divided by 100000. Each two adjacent pieces share a knot.
EDGES = (R(0), R(9,200), R(1,4), R(1,2), R(1))
ROWS = (
    ("surface lower", -1, (12510,12654,12510,12510,12514,12510,12510,13302,13630,13832,13941,
                            14075,14003,13963,13928,13910,13873,13899,13935,13965,13998)),
    ("surface upper",  1, (56240,50067,49244,48085,48210,48386,49495,53685,52613,53048,52524,
                            52249,50215,48174,46190,44466,41002,38583,38074,38012,38002)),
    ("centre lower",   1, (17998,16412,15984,15568,15446,15369,15074,15935,15738,15866,15774,
                            15739,15344,14922,14494,14110,13342,12735,12587,12542,12510)),
    ("centre upper",  -1, (47502,46122,45455,45461,45590,45905,47286,52863,53937,55188,55664,
                            56240,55610,55258,54930,54731,54317,55505,52970,56202,56240))
)
x = var("x")

def scaled_bernstein(p):
    """Integer multiples of Bernstein coefficients, scaled by a common denominator and C(n,i)."""
    (n,) = p.degrees("x")
    den = lcm(*(c.denominator for c in p.values()))
    v = [0]*(n+1)
    for k,c in p.items():
        j = len(k)
        a = c.numerator*(den//c.denominator)
        for i in range(j,n+1):
            v[i] += a*comb(n-j,i-j)
    return v

def prove(p, centre=False):
    v = scaled_bernstein(p)
    if centre:
        assert v[0] == 0
        v = v[1:]
    if min(v)>0:
        return len(v),0
    # Subdivide with de Casteljau. Each level scales both children by 2^degree.
    n=len(v)-1
    den=lcm(*(comb(n,i) for i in range(n+1)))
    row=[a*(den//comb(n,i)) for i,a in enumerate(v)]
    def recurse(row, depth):
        if min(row)>0:
            return len(row),depth
        assert depth<12 and row[0]>0 and row[-1]>0, (depth,row[0],row[-1])
        left,right=[],[]
        while row:
            left.append(row[0]<<(len(row)-1))
            right.append(row[-1]<<(len(row)-1))
            row=[a+b for a,b in zip(row,row[1:])]
        n1,d1=recurse(left,depth+1)
        n2,d2=recurse(right[::-1],depth+1)
        return n1+n2,max(d1,d2)
    return recurse(row,0)

def rates(y,A,inner):
    """Return pairs of positive multiples of (DA,Dy) for the two endpoints."""
    w=1-y
    P=w**12
    W=1-P
    base=5+6*P
    U=A*base/5
    alpha=P*U/5
    Z=U*W*(1-alpha)
    controls=((4,1+34*y,1+40*y),(2,3-2*y,3)) if inner else ((9,1+9*w**4,1),(7,7,2))
    for k,m,n in controls:
        G=(3*m*w**k-n)*(1+2*Z)
        J=W*(1+2*alpha)*(5*m*(1-alpha)+n*U*w**(12-k))-3*w**(12-k)*(n-m*w**k)
        F=w**(12-k)*G+(1-2*alpha)*J
        yield (12*w**(11-k)*A*(base*(W*G-(1+U*(1-2*P)/5)*w**k*J)+6*W*F*w**k), base*W*F)

def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert ROWS[0][2][-1] < 14000 < 38000 < ROWS[1][2][-1]
    assert ROWS[2][2][0] < 18000 < 47500 < ROWS[3][2][0]
    for name,sgn,row in ROWS:
        assert len(row)==21 and 12500<min(row)<=max(row)<56250
        count=total=depth=0
        for i,(l,h) in enumerate(zip(EDGES,EDGES[1:])):
            A=sum(comb(5,j)*x**j*(1-x)**(5-j)*row[i*5+j] for j in range(6))/100000
            y=l+(h-l)*x
            for DA,Dy in rates(y,A,h<=R(1,4)):
                n,d=prove(sgn*((h-l)*DA-A.partial("x")*Dy),i==0)
                count+=1
                total+=n
                depth=max(depth,d)
        print(name, count, "signs,",total,"positive coefficients, maximum depth",depth,flush=True)
    print("PASS")
if __name__=="__main__":
    main()
