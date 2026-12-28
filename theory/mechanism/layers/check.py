"""Check the pressure and sound-speed constraints by exact rational arithmetic."""
from fractions import Fraction as Q
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Run without -O so that all sign tests are executed.")


class I:
    """Closed intervals with rational endpoints."""
    def __init__(self, lo, hi=None):
        self.lo, self.hi = Q(lo), Q(lo if hi is None else hi)
        assert self.lo <= self.hi

    def __add__(a, b):
        b = box(b)
        return I(a.lo + b.lo, a.hi + b.hi)

    __radd__ = __add__

    def __neg__(a):
        return I(-a.hi, -a.lo)

    def __sub__(a, b):
        return a + (-box(b))

    def __rsub__(a, b):
        return box(b) - a

    def __mul__(a, b):
        b = box(b)
        v = (a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi)
        return I(min(v), max(v))

    __rmul__ = __mul__

    def __truediv__(a, b):
        b = box(b)
        assert b.lo > 0
        return a * I(1/b.hi, 1/b.lo)

    def __rtruediv__(a, b):
        return box(b) / a

    def __lt__(a, b):
        return a.hi < box(b).lo

    def __gt__(a, b):
        return box(b).hi < a.lo

    def __str__(a):
        low, high = a.lo * 10**12, a.hi * 10**12
        def fmt(i):
            p, q = divmod(abs(i), 10**12)
            return ("-" if i < 0 else "") + f"{p}.{q:012d}"
        return "[" + fmt(low // 1) + ", " + fmt(-(-high // 1)) + "]"


def box(x):
    return x if isinstance(x, I) else I(x)


GRID = 10**40


def power(x, n, d):
    """Enclose x^(n/d) by monotonicity and two integer-root brackets."""
    def below(t):
        m = (t**n * GRID**d) // 1
        a, b = 0, 1 << (m.bit_length() // d + 1)
        while a + 1 < b:
            mid = (a+b)//2
            if mid**d <= m:
                a = mid
            else:
                b = mid
        assert a**d <= m < (a+1)**d
        return a
    x = box(x)
    assert x > 0
    return I(Q(below(x.lo), GRID), Q(below(x.hi) + 1, GRID))


@lru_cache(maxsize=None)
def small_log(t):
    """For 1<=t<=2, sum 2*atanh(z) with z<=(1/3); bound the tail."""
    assert 1 <= t <= 2
    z = (t-1)/(t+1)
    n = 36
    u, acc = z, Q(0)
    for k in range(n):
        acc += 2*u/(2*k+1)
        u *= z*z
    tail = 2*u/((2*n+1)*(1-z*z))
    return I(Q((acc*GRID)//1, GRID), Q(((acc+tail)*GRID)//1 + 1, GRID))


def log(x):
    def one(t):
        assert t > 0
        k = 0
        while t > 2:
            t /= 2
            k += 1
        while t < 1:
            t *= 2
            k -= 1
        return small_log(t) + k*small_log(Q(2))
    x = box(x)
    return I(one(x.lo).lo, one(x.hi).hi)


q, b, jump, K = Q(5, 19), Q(5, 14), Q(1, 10), 100


def hmin(u, e, v, f, k):
    """Minimum drop with endpoint energies e, f and 1 <= epsilon' <= k."""
    t = (f-e-(v-u))/(k-1)
    assert 0 < t < v-u
    z = u+e+(k+1)*t
    return log(z/(u+e))/(k+1) + log((v+f)/z)/2


def bracket(label, start, increasing):
    """Prove opposite signs at the two printed endpoints."""
    lo, hi = I(start), I(start) + Q(1, 10**12)
    assert increasing(lo) < 0 < increasing(hi)
    print(label, I(lo.lo, hi.hi))


def check(name, xt, A, w_try, w_ok, starts):
    print(name)
    x, w, good = I(xt), I(w_try), I(w_ok)
    C = 1 + jump - b*x
    def E(p):
        return C * power(p/x, 5, 19) + b*p
    def H(u, v):
        return log((E(v)+v)/(E(u)+u)) - q*log(v/u)
    def centre(a):
        return x * power(11*a*C/(x*(25-11*a*(1+b))), 19, 14)
    def slope(p):
        return q*(E(p)+p)/p

    p = [centre(Q(a, 1000)) for a in A]
    assert x*(1+good) < p[0] and all(l < r for l,r in zip(p,p[1:]))
    assert 1 < slope(p[-1]) < slope(x) < K
    print("centre pressure / outer density, enthalpy from transition, dE/dp")
    for a,z in zip(A,p):
        print(f"A={a}/1000", z, H(x,z), slope(z))
    assert Q(1,8) < H(x,p[0]) < H(x,p[1]) < Q(17,100)
    assert E(p[1])/3+p[1] < Q(13,10)

    v = x*(1+w)
    print("target width", w, "maximum floor for chord", x*w/(E(v)-1),
          "and linear deficit", 1/(slope(x)+jump/(x*w)))
    deficit = E(v)-1-K*x*w
    if name == "H4":
        assert deficit > 0
        print("minimum remaining sharp fraction, general", deficit,
              "and linear deficit", jump-(K-slope(x))*x*w)
        t = I(".15")
        assert x*t/(E(x*(1+t))-1) > Q(1,K) > 1/(slope(x)+jump/(x*t))
        print("at width 0.15, maximum floor for chord", x*t/(E(x*(1+t))-1),
              "and linear deficit", 1/(slope(x)+jump/(x*t)))
    else:
        assert deficit < 0
    bracket("minimum width for chord", starts[0], lambda t: 1+K*x*t-E(x*(1+t)))
    print("minimum width for linear deficit", jump/(x*(K-slope(x))))
    bracket("minimum width to restore enthalpy in the layer", starts[1],
            lambda t: H(x,x*(1+t)) - hmin(x,1,x*(1+t),E(x*(1+t)),K))
    print("maximum floor with only first density fixed", (p[0]-x)/(E(p[0])-1))
    bracket("maximum floor with all centres and enthalpies fixed, free rejoin",
            starts[2], lambda s: hmin(x,1,p[0],E(p[0]),1/s)-H(x,p[0]))

    v = x*(1+good)
    assert slope(x)+jump/(x*good) < K
    gap = hmin(x,1,v,E(v),K)-H(x,v)
    cap = H(v,p[0])-hmin(v,E(v),p[0],E(p[0]),K)
    linear_upper = jump*x*good/(2*(1+x)*(1+jump+x))
    assert 0 < gap < linear_upper < x*good/(1+x) < cap
    print("feasible test width", good, "minimum linear-deficit sound speed squared",
          1/(slope(x)+jump/(x*good)))
    print("layer minimum enthalpy excess", gap, "linear deficit upper bound",
          linear_upper, "available above-layer correction", cap)
    print("required peak positive core density correction >=",
          gap*(E(v)+v)*(E(p[0])+p[0])/(p[0]-v))
    print()


check("SLy", ".038", [310,312,313,314,560], ".04", ".04",
      (".028543015319", ".147637507107", ".161881182189"))
check("H4", ".0095", [221,222,223,225,360], ".12", ".16",
      (".148677310025", ".480388651226", ".077593493264"))

# Conditional baryon estimates. No path or variational hypothesis is tested here.
h0, xmax = Q(1,600), Q(38,1000)
assert (1+xmax)*(K+1)/(2*(1-(K+1)*h0/3)) < 56
assert jump-56*h0 > 0
assert log(2) > 4*Q(17,100)  # f_1 >= exp(-4h_*) > 1/2 on the trial shell.


def weight(A, d):
    # e^(-2h_c) >= 1-2(0.17), 1-e^(-4d) >= 4d/(1+4d).
    return Q(66,100)/A * power(4*d/((1+4*d)*2*A),1,2)


path = weight(Q(13,10), Q(1,10)-h0)*(jump*h0**2/2-Q(56,3)*h0**3)
trial = (weight(Q(13,10),Q(1,8)-jump) * (1-jump/112)
         * jump**3/(3*224*K*(1+xmax+2*jump)))
assert path > Q(8,10**9) and trial > Q(1,10**9)
print("conditional baryon lower bound, fixed-M path", path, "fixed-M trial", trial)
print("All exact rational inequalities passed.")
