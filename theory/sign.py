"""Exact rational sign proof for the I–Love–Q source. Python stdlib only.

Run python3 sign.py with assertions enabled. No stellar data or floating point.
See PROOF.md for hypotheses, the analytic comparison and surface matching.
"""
from fractions import Fraction as F
from itertools import product
from math import comb


class Poly(dict):
    """Sparse rational polynomial. A monomial is a sorted tuple of letters."""
    def __init__(self, x=0):
        if isinstance(x, dict):
            super().__init__(x)
        else:
            assert isinstance(x, (int, F))
            super().__init__({(): F(x)} if x else {})

    def __add__(self, other):
        ans = Poly(self)
        for k, c in Poly(other).items():
            ans[k] = ans.get(k, 0) + c
            if not ans[k]:
                del ans[k]
        return ans

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        ans = Poly()
        other = Poly(other)
        for k, a in self.items():
            for j, b in other.items():
                m = tuple(sorted(k + j))
                ans[m] = ans.get(m, 0) + a*b
                if not ans[m]:
                    del ans[m]
        return ans

    __rmul__ = __mul__

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        out = Poly(1)
        for _ in range(n):
            out = out*self
        return out

    def __truediv__(self, q):
        return self*F(1, q)

    def partial(self, letter, divide=False):
        ans = Poly()
        for k, c in self.items():
            n = k.count(letter)
            if divide:
                assert n > 0
            if n:
                m = list(k)
                m.remove(letter)
                ans[tuple(m)] = c if divide else n*c
        return ans

    def sub(self, **replace):
        out = Poly()
        for k, c in self.items():
            term = Poly(c)
            for x in k:
                term = term*replace.get(x, var(x))
            out = out + term
        return out

    def degrees(self, names):
        assert all(x in names for k in self for x in k)
        return tuple(max(k.count(x) for k in self) for x in names)

    def bernstein(self, names, degrees):
        """Power to tensor Bernstein coefficients, including zero terms."""
        assert all(n <= m for n, m in zip(self.degrees(names), degrees))
        terms = [(tuple(k.count(x) for x in names), c) for k, c in self.items()]
        for idx in product(*(range(n+1) for n in degrees)):
            value = F(0)
            for powers, c in terms:
                for i, n, j in zip(idx, degrees, powers):
                    if i < j:
                        break
                    c *= F(comb(i, j), comb(n, j))
                else:
                    value += c
            yield idx, value


def var(x):
    return Poly({(x,): F(1)})


g, b, a, t, e, r = (var(x) for x in "gbater")  # e=eta, r=5 eta/(12 g)
d = 1+2*(1-b)*g                               # d=1/f
m = 4-3*b
dg = g*(a+2*b-1+(a-2)*g)
db = b*(3-a-2*b)-a*g*(1-b)
dt = 2*d+t*(3-2*a-4*b+(2+a)*g-2*t)
de = -e**2-3*e+a*g*(4+e)
lam = -2*t-2-2*e+2*a*g


def D(p):
    assert not p.partial("a") and not p.partial("r")
    return sum(p.partial(x)*v for x, v in zip("gbte", (dg, db, dt, de)))


def source():
    """Differentiate the proposed comparison directly in the projected system."""
    assert D(d) == 2*g*(a-1)*d
    assert (dg+2*db).sub(g=4-2*b) == 4*(3-2*b)*(a-3+2*b)
    assert (dt-2*dg).sub(t=2+2*g) == -4*a-8*b-4*a*g-16*b*g
    k = F(12, 5)
    assert (de-k*dg).sub(e=k*g) == g*((4-k)*(a-3+2*b)-8*b+k*(2-k)*g)
    z = (1-b)*g                              # d z
    Z = 2*z*(d-z)-t*g                        # d^2 Z
    J = d*m-t*((d+g)*m+5*b*d)                # d m J
    u = d*J*e**2/12-(1+e/3)**2*m*Z           # d^2 m (E - 3B)
    p, q = 2*a*g/3, e**2/6
    forcing = (d*(1+g)+t*g**2)*(p+q)+d*t*(p-q)/2  # d (DB - lambda B)
    total = 3*d*m**2*forcing + m*D(u) - (m*(lam+4*g*(a-1))-3*db)*u
    return total.sub(e=k*g*r).partial("g", divide=True)  # d^2 m^2 R / g


def second_form():
    """Separately expanded local terms, also used in the numerical quadrature."""
    z, p = (1-b)*g, b*g                     # d z and d P
    h = F(4, 5)*r*g
    chi = 1+h
    J = d*m-t*((d+g)*m+5*b*d)
    Z = 2*z*(d-z)-t*g
    phi = a*(2+t*(d+2*p))-b*(4*(d-z)+2*t*(d+2*g))
    hat = (4*p*m-10*b*d)*m*d**2
    hat += t*((4*p*g+a*(2*d-2*z*g)+2*b*(2*d+g))*m**2*d
              +(5*b*m*(1+2*a+4*b-(2+a)*g)-20*db)*d**2)
    leading = (2+2*g+t)*d**2*m**2+2*t*g**2*d*m**2+2*h*J*d*m
    return (a*(leading-2*chi*Z*m**2/3) + F(12, 25)*r**2*g*hat
            -chi**2*phi*m**2)


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    residual = source()
    assert residual == second_form()
    assert residual.degrees("gbatr") == (4, 5, 1, 1, 2)
    print("Inward faces and two equivalent source polynomials verified.")
    print("Terms", len(residual), "degrees (g,b,a,t,rotation)", residual.degrees("gbatr"))
    weight = m**2*(a*g*d**2+b*d)              # d^2 m^2 (alpha g + P) / g
    n = zeros = 0
    bounds = []
    for high_a, av in enumerate((b, 3-2*b)):
        for high_t, tv in enumerate((0, 2+2*g)):
            def box(poly):
                return poly.sub(a=av, t=tv).sub(g=g*(4-2*b))
            p, q = box(residual), box(weight)
            degrees = p.degrees("gbr")
            tally = 0
            for j, k in product(range(2), repeat=2):
                def bern(poly):
                    return poly.sub(b=(b+j)/2, r=(r+k)/2).bernstein("gbr", degrees)
                for (idx, value), (idy, w) in zip(bern(p), bern(q)):
                    assert idx == idy
                    n += 1
                    tally += 1
                    assert 0 <= w/4 <= value <= 108*w
                    if w:
                        bounds.append(value/w)
                    else:
                        zeros += 1
            print("a face", high_a, "t face", high_t, "degree", degrees, "coefficients", tally)
    assert n == 2784 and zeros == 78
    print("Total", n, "common zeros", zeros)
    print("Extrema of positive coefficient ratios", min(bounds), max(bounds))
    print("PASS  (alpha*g + P)/4 <= source <= 108*(alpha*g + P)")


if __name__ == "__main__":
    main()
