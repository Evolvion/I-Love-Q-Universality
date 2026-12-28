"""Rigorous SLy22 slopes and enthalpy changes, independent of the stellar ODE.

Run python3 -B check_sly22.py [path/to/SLy22.txt]. Only Python 3 is needed.
All tests cover the coarse cube and therefore the nested refined cube.
"""
from fractions import Fraction as Q
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run without -O so the certificate checks are active.")

SCALE = 10**32


class I:
    """Rational intervals on a fixed grid. Round outwards after each operation."""

    def __init__(self, lo, hi=None):
        self.lo = (Q(lo) * SCALE) // 1
        self.hi = -((-Q(lo if hi is None else hi) * SCALE) // 1)
        assert self.lo <= self.hi

    @staticmethod
    def grid(lo, hi):
        assert lo <= hi
        a = object.__new__(I)
        a.lo, a.hi = lo, hi
        return a

    def __add__(a, b):
        b = box(b)
        return I.grid(a.lo + b.lo, a.hi + b.hi)

    __radd__ = __add__

    def __neg__(a):
        return I.grid(-a.hi, -a.lo)

    def __sub__(a, b):
        return a + (-box(b))

    def __rsub__(a, b):
        return box(b) - a

    def __mul__(a, b):
        b = box(b)
        v = (a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi)
        return I.grid(min(v)//SCALE, -((-max(v))//SCALE))

    __rmul__ = __mul__

    def __truediv__(a, b):
        b = box(b)
        assert b.lo > 0
        return a * I.grid(SCALE**2 // b.hi, -((-SCALE**2)//b.lo))

    def __rtruediv__(a, b):
        return box(b) / a

    def __lt__(a, b):
        return a.hi < box(b).lo

    def __gt__(a, b):
        return box(b).hi < a.lo

    def __str__(a):
        def display(i):
            p, q = divmod(abs(i), 10**12)
            return ("-" if i < 0 else "") + f"{p}.{q:012d}"
        factor = SCALE // 10**12
        return f"[{display(a.lo//factor)}, {display(-((-a.hi)//factor))}]"


def box(x):
    return x if isinstance(x, I) else I(x)


def power(x, n, d):
    """Enclose x^(n/d) by monotonicity and two integer-root brackets."""
    def lower(t):
        m = t**n * SCALE**d // SCALE**n
        a, b = 0, 1 << (m.bit_length()//d + 1)
        while a+1 < b:
            r = (a+b)//2
            if r**d <= m:
                a = r
            else:
                b = r
        assert a**d <= m < (a+1)**d
        return a
    x = box(x)
    assert x > 0
    return I.grid(lower(x.lo), lower(x.hi)+1)


x, b, jump, width = Q(38, 1000), Q(5, 14), Q(1, 10), Q(22, 100)
C = 1 + jump - b*x


def enthalpy(start, step, spline=None):
    """Integrate the enthalpy difference in Y=start+step*t, 0<=t<=1."""
    def coeff(t, order):
        # Taylor coefficients are derivatives divided by factorials.
        Y = start + step*t
        p = [x*power(Y, 19, 5)]
        for i in range(order+1):
            p.append(p[i]*(Q(19, 5)-i)*step/((i+1)*Y))
        H = [(1+b)*v for v in p]
        H[0] += C*Y
        H[1] += C*step
        if spline is None:
            corr = [jump*v/(width*x) for v in p]
            corr[0] -= jump*(1+width)/width
        else:
            c0, c1, c2 = spline
            corr = [c0+t*(c1+t*c2), c1+2*t*c2, c2, I(0), I(0)]
        # Divide -corr*p' by H*(H+corr) as power series.
        den, ans = [], []
        for i in range(order+1):
            den.append(sum(H[j]*(H[i-j]+corr[i-j]) for j in range(i+1)))
            num = -sum(corr[j]*(i-j+1)*p[i-j+1] for j in range(i+1))
            ans.append((num-sum(den[j]*ans[i-j] for j in range(1, i+1)))/den[0])
        return ans

    # Integrate the cubic about the midpoint. The fourth Taylor coefficient
    # on the whole panel multiplies the integral of the fourth power.
    total = I(0)
    panels = 16
    h = Q(1, panels)
    for i in range(panels):
        centre = coeff(I((i+Q(1, 2))*h), 2)
        fourth = coeff(I(i*h, (i+1)*h), 4)[4]
        total += h*(centre[0] + centre[2]*h**2/12 + fourth*h**4/80)
    return total


def verify(path):
    it = iter(path.read_text().split())
    assert Q(next(it)) == width and Q(next(it)) == 0
    n = int(next(it))
    assert n == 30
    bands = []
    for expected in ([17, 19, 22, 24, 26], [11, 15, 20, 23, 25]):
        z = [Q(0)] + [Q(next(it)) for _ in range(n-1)] + [Q(1)]
        c = [I(0)] + [I(next(it)) for _ in range(n)] + [I(0)]
        active = [int(next(it)) for _ in range(5)]
        assert active == expected and all(a < b0 for a,b0 in zip(z,z[1:]))
        bands.append((z,c,active))

    def centre(a):
        return power(11*a*C/(x*(25-11*a*(1+b))), 5, 14)
    edges = [power(1+width, 5, 19), centre(Q(312,1000)), centre(Q(56,100))]
    assert 1 < edges[0] < edges[1] < edges[2]
    inv0 = b + 5*C/(19*x) + jump/(width*x)
    inv1 = b + 5*C/(19*x*power(1+width,14,19)) + jump/(width*x)
    assert 1 < inv1 < inv0 < 20
    assert jump/(20*x-Q(5,19)*(1+jump+x)) == Q(38,175)
    ramp = I.grid(box(1/inv0).lo, (1/inv1).hi)
    assert Q("0.05017") < ramp < Q("0.99912")
    print("ramp c_s^2", ramp)
    change = enthalpy(I(1), edges[0]-1)
    assert change > 0
    for j,(z,c,active) in enumerate(bands):
        for i in active:
            c[i] += I(next(it)) + I("-1e-18", "1e-18")
        dy = edges[j+1]-edges[j]
        speeds = []
        for i in range(n):
            h = z[i+1]-z[i]
            L = 2*(c[i+1]-c[i])/(z[i+1]-z[max(i-1,0)])
            R = 2*(c[i+2]-c[i+1])/(z[min(i+2,n)]-z[i])
            y, v = edges[j]+dy*z[i], dy*h
            V, W = C+L/dy, (R-L)/dy
            # The derivative of (V+Wt)/(y+vt)^(14/5) has affine numerator.
            left = W*y-Q(14,5)*v*V
            right = W*(y+v)-Q(14,5)*v*(V+W)
            assert left*right > 0, (j,i,"possible stationary point")
            for t in (0,1):
                inv = b + 5*(V+W*t)/(19*x*power(y+v*t,14,5))
                assert 1 < inv < 20, (j,i,t,inv)
                speeds.append(1/inv)
            change += enthalpy(y, v, (c[i+1]-h*L/2, h*L, h*(R-L)/2))
        bounds = I.grid(min(v.lo for v in speeds), max(v.hi for v in speeds))
        print("band",j,"c_s^2",bounds,"cumulative delta H_c",change)
        assert bounds > Q("0.05017") and bounds < Q("0.99912")
        if j == 0:
            assert Q("-2.222e-6") < change < Q("-2.221e-6")
        else:
            assert Q("5.237e-7") < change < Q("5.238e-7")
    assert next(it,None) is None
    print("PASS. SLy22 slopes and signed enthalpy changes on both cubes.")


if __name__ == "__main__":
    if len(sys.argv) > 2:
        raise SystemExit("usage: python3 -B check_sly22.py [SLy22.txt]")
    verify(Path(sys.argv[1]) if len(sys.argv)==2 else Path(__file__).with_name("SLy22.txt"))
