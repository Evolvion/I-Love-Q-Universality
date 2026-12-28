"""Reconstruct the proposed Chebyshev barrier. Write the integer witness to stdout.

This is an optional floating-point search, not part of the proof. Only the
independent sign tests in verify.cpp decide if the result is usable.
"""
import sys

import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.fft import dctn


# The two theorems use different polynomial data and density controls.
ONE_SIDED = False


def nodes(n):
    return 0.5 - 0.5 * np.cos(np.arange(n + 1) * np.pi / n)


def differentiate(n):
    basis = cheb.chebvander(2 * nodes(n) - 1, n)
    deriv = cheb.chebder(np.linalg.inv(basis), axis=0, scl=2)
    return basis[:, :n] @ deriv


def interpolate(n, x):
    return cheb.chebvander(2*x - 1, n) @ np.linalg.inv(cheb.chebvander(2*nodes(n) - 1, n))


def flow(y, A, bulk):
    """d log r/dy, dA/dy and the coefficients at each density endpoint."""
    w = 1 - y
    P, W = w**12, 1 - w**12
    base = 1 + 1.2*P
    U = A*base
    alpha = P*U/5
    g, Z = U*W*(1+2*alpha), U*W*(1-alpha)
    if bulk:
        k, m = [2, 4], [1-2*y/3, (1+34*y)/(1+40*y)]
    else:
        k, m = [7, 9], [3.5, 1+9*w**4]
    if ONE_SIDED:
        k[0], m[0] = 0, 1.
    k = np.array(k)[:, None, None]
    m = np.array(m)[:, None, None]
    q, wp = m*w**k, w**(12-k)
    G = (3*q-1)*(1+2*Z)
    J = 5*W*(1+2*alpha)*(m*(1-alpha)+U*wp/5) - 3*wp*(1-q)
    F = wp*G+(1-2*alpha)*J
    dy = W*F/12
    dA = A*(W*G-(1+U*(1-2*P)/5)*w**k*J+1.2*W*F*w**k/base)
    a = 3*(q*(1-alpha)+alpha)/(1+2*alpha)
    d = 3*(1-q)*(1-alpha)/(1+2*alpha)
    tau = w**(11-k)/dy
    return tau, dA*tau, a, d, g, Z


def barrier(state):
    t, v, L, vl, vu, ll, lu = state
    return np.array([t, v+vl, v+vu, L+ll, L+lu])


class Grid:
    def __init__(self, na, nx):
        self.na, self.nx = na, nx
        self.A = (0.125 + (0.5625 - 0.125)*nodes(na))[:, None]
        self.X = nodes(nx)[None, :]
        self.D = differentiate(na)/(0.5625 - 0.125)
        self.Dx = differentiate(nx).T

    def residual(self, y, bulk, p, dy):
        """Four signed face velocities on an oversampled grid."""
        t, vl, vu, ll, lu = p
        da, dx = self.D @ p, p @ self.Dx
        tau, ad, a, d, g, Z = flow(y, self.A, bulk)
        xd = (tau*(2*(1+2*Z)+t*(-3+2*d+(2+a)*g-2*t))-dy[0]-ad*da[0])/dx[0]
        H = 1+g+t*g*g/(1+2*Z)

        def drag(v):
            return tau*(g+(5-d-2*g)*v-4*a*v*v)

        def source(v, L):
            return tau*((6-d+(a-2)*g-2*t-8*a*v)*L+24*a*(H+t/2)*v*v+6*g*(H-t/2))

        def transport(j):
            return dy[j]+ad*da[j]+xd*dx[j]

        cost = tau*6*a*(H+t/2)*(vu-vl)**2
        return np.array([drag(vl)-transport(1), transport(2)-drag(vu),
                         np.minimum(source(vl, ll), source(vu, ll))-transport(3)-cost,
                         transport(4)-np.maximum(source(vl, lu), source(vu, lu))])


class Search(Grid):
    def __init__(self, na, nx):
        super().__init__(na, nx)
        self.wide = Grid(2*na, 4*nx)
        self.wa = interpolate(na, nodes(2*na))
        self.wx = interpolate(nx, nodes(4*nx)).T
        self.spacing = np.diff(self.X, axis=1)
        self.sign = np.array([-1., 1, -1, 1])[:, None, None]
        self.margin = np.array([0.00011, 0.00011, 0.00065, 0.00065])[:, None, None]

    def initial(self):
        v = 5/12 + 11/30*self.A
        t = 0.5 + 0.004*(2*self.X-1) + 0*v
        return np.stack([t, 0*t+v, 0*t+7.5*v, 0*t-.003, 0*t+.003, 0*t-.026, 0*t+.026])

    def velocity(self, y, s, bulk):
        """Move a reference surface and four offsets around it."""
        t, v, L, vl, vu, ll, lu = s
        tx, vx, lx = s[:3] @ self.Dx
        ta, va, la, vla, vua, lla, lua = self.D @ s
        tau, ad, a, d, g, Z = flow(y, self.A, bulk)
        H = 1+g+t*g*g/(1+2*Z)

        def mix(u):
            return u[0]+self.X*(u[1]-u[0])

        def drag(v):
            return tau*(g+(5-d-2*g)*v-4*a*v*v)

        def source(v, L):
            return tau*((6-d+(a-2)*g-2*t-8*a*v)*L+24*a*(H+t/2)*v*v+6*g*(H-t/2))

        tide = tau*(2*(1+2*Z)+t*(-3+2*d+(2+a)*g-2*t))
        ty = mix(tide-ad*ta) + .00024*(2*self.X-1)
        vy, ly = mix(drag(v)-ad*va), mix(source(v, L)-ad*la)
        xd = (tide-ad*ta-ty)/tx
        low_v = drag(v+vl)-ad*(va+vla)-xd*vx-vy
        high_v = drag(v+vu)-ad*(va+vua)-xd*vx-vy
        cost = tau*6*a*(H+t/2)*(vu-vl)**2
        low_L = np.minimum(source(v+vl, L+ll), source(v+vu, L+ll))-ad*(la+lla)-xd*lx-ly-cost
        high_L = np.maximum(source(v+vl, L+lu), source(v+vu, L+lu))-ad*(la+lua)-xd*lx-ly
        raw = np.array([-low_v, high_v, -low_L, high_L])

        # An upwind slope keeps the search stable. Add the defect relative
        # to the differentiated polynomial to retain room for the proof.
        u = s[3:]*self.sign
        upwind = np.diff(u, axis=2)/self.spacing
        vals = raw-xd*(u @ self.Dx)[:, None]
        r0 = raw[:, 0]-xd[0]*np.concatenate([upwind, upwind[:, :, -1:]], axis=2)
        r1 = raw[:, 1]-xd[1]*np.concatenate([upwind[:, :, :1], upwind], axis=2)
        r0[:, :, -1] = r1[:, :, 0] = -1.e8
        du = np.maximum(r0, r1)
        pad = np.max(vals-du[:, None], (1, 3))[:, :, None]
        if ONE_SIDED:
            margin, safety = .175*self.margin, 1.1
            slope = .55*(du+pad)+(1.-.55)*vals.max(1)+margin
        else:
            margin, safety = self.margin, 1.25
            slope = du+pad+margin
        f = np.concatenate([np.array([ty, vy, ly]), slope*self.sign])
        defect = self.wide.residual(y, bulk, self.wa @ barrier(s) @ self.wx,
                                    self.wa @ barrier(f) @ self.wx)
        pad = np.maximum(0, (margin[:, 0, 0]-defect.min((1, 2, 3)))*safety)
        f[3:] += self.sign*pad[:, None, None]
        bump = (1./8192/y)**5
        dv = .003/(1+(y/.035)**6)+.35*bump+.000004/y/(1+100*y)
        dh = .105/(1+(y/.035)**6)+3*bump+.00032/y/(1+100*y)
        f[3:] += self.sign*np.array([dv, dv, dh, dh])[:, None, None]
        return f

    def advance(self, bulk, y, s, h):
        a = self.velocity(y, s, bulk)
        b = self.velocity(y+h/2, s+h*a/2, bulk)
        c = self.velocity(y+h/2, s+h*b/2, bulk)
        d = self.velocity(y+h, s+h*c, bulk)
        return s+h*(a+2*b+2*c+d)/6


def panel(grid, state, start, end, ny, previous):
    x = start
    data = [barrier(state)]
    for y in (start+(end-start)*nodes(ny))[1:]:
        while y > x+1e-16:
            h = min(.002, y-x, x*.09*(7/grid.nx)**2)
            state = grid.advance(end <= .25, x, state, h)
            x += h
        data.append(barrier(state))
    c = dctn(np.asarray(data)[::-1, :, ::-1, ::-1], type=1, axes=(0, 2, 3))/(ny*grid.na*grid.nx)
    c[[0, -1]] *= .5
    c[:, :, [0, -1]] *= .5
    c[:, :, :, [0, -1]] *= .5
    ends = c.copy()
    ends[0] = np.sum(c*(-1)**np.arange(len(c))[:, None, None, None], 0)
    ends[1] = np.sum(c, 0)
    if previous is not None:
        ends[0] = previous
    return state, ends


def main():
    ny, na, nx = (8, 8, 20) if ONE_SIDED else (6, 8, 7)
    edges = [2.**-13] + [2.**i*(1.+j/4) for i in range(-13, -3) for j in range(1, 5)]
    edges += [.125+j/64 for j in range(1, 57)]
    grid = Search(na, nx)
    state, previous = grid.initial(), None
    print(ny, na, nx, len(edges)-1)
    for start, end in zip(edges, edges[1:]):
        state, coeff = panel(grid, state, start, end, ny, previous)
        previous = coeff[1]
        print(int(start*2**20), int(end*2**20))
        integers = np.rint(coeff*2.**52).astype(np.int64)
        np.savetxt(sys.stdout, integers.reshape(-1, nx+1), fmt='%i')


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--one-sided']):
        raise SystemExit('usage: construct.py [--one-sided] > proposal.txt')
    ONE_SIDED = bool(sys.argv[1:])
    main()
