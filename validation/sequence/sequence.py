"""Fixed-mass test of the reference and two continuous SLy hybrid laws. No fitting of any coefficient."""
from pathlib import Path
from math import exp, log, log1p, sqrt
from functools import lru_cache
import sys
import csv
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PPoly
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
EDITION = HERE.parents[1]
sys.path.insert(0, str(EDITION/'validation'))
import independent_layer as raw
MECH = EDITION/'theory'/'mechanism'
LAWS = {'sharp': None, 'SLy22': MECH/'layers'/'SLy22.txt',
        'SLy04': MECH/'layers'/'SLy04.txt'}
X0, UNIT, MANTLE = raw.mantle('SLy')
P1, P2 = [raw.central(X0, a) for a in (.312, .560)]
F = ('M', 'R', 'Lambda2','Ibar','Qbar','hc','Mb')
ALPHA = 5/19
L0 = 2.e-11

def sharp(p):
    return (1.1 - 5*X0/14)*(p/X0)**ALPHA + 5*p/14

def pieces(path):
    """Fixed lower pressure and density function for each segment, outside in."""
    if path is None:
        return [(X0, sharp)]
    rows = path.read_text().splitlines()
    width, tip, m = map(float, rows[0].split())
    assert tip == 0
    top = X0*(1+width)
    stages = [(X0, lambda p: sharp(p) - .1*(top-p)/(top-X0))]
    shifts = np.array([float(i) for i in rows[7:]]).reshape(2,-1)
    for i, (lo,hi) in enumerate(((top, P1), (P1, P2))):
        knots, c, indices = [np.fromstring(s, sep=' ') for s in rows[1+3*i:4+3*i]]
        assert (len(knots),len(c),len(indices)) == (m-1,m,len(shifts[i]))
        c[indices.astype(int)-1] += shifts[i]
        pp = PPoly.from_spline((np.r_[0.,0.,0.,knots,1.,1.,1.],np.r_[0.,c,0.],2))
        a = (lo/X0)**ALPHA
        b = (hi/X0)**ALPHA
        for j in range(2,len(pp.x)-3):
            y = a + (b-a)*pp.x[j]
            lower = lo if j == 2 else X0*y**(1/ALPHA)
            A,B,C = map(float,pp.c[:,j])
            def eos(p,y=y,w=b-a,A=A,B=B,C=C):
                u = ((p/X0)**ALPHA - y)/w
                return sharp(p) + (A*u+B)*u+C
            assert abs(eos(lower)-stages[-1][1](lower)) < 3e-14
            stages.append((lower,eos))
    assert abs(stages[-1][1](P2)-sharp(P2)) < 3e-14
    return stages

CORE = {tag:pieces(p) for tag,p in LAWS.items()}

@lru_cache(None)
def projected(tag, pc, tol):
    """Use the projected tide and forced rotation of the main paper."""
    assert 2*X0 < pc <= P2
    stage = [(p,e) for p,e in reversed(CORE[tag]) if p < pc*exp(-L0)]
    stage += [(p, lambda p,e=e:e(p)[0]) for p,e in MANTLE]
    # lambda=log(pc/p), X=4*pi*epsilon_o*r^2, b=m/(rX).
    e0 = stage[0][1](pc)
    H0 = e0+pc
    s0 = e0/3+pc
    hc0 = L0*pc/H0
    X = 2*hc0/s0
    v = 5*s0/(4*H0)
    init = [X, e0/3+(stage[0][1](pc*exp(-L0))-e0)/5, .5, v, 7.5*v,
            hc0, X**1.5*H0/3]
    begin = L0
    for end, eos in stage:
        def rhs(lam, y):
            p = pc*exp(-lam)
            e = eos(p)
            X,b,t,v,L,h,N = y
            f = 1-2*X*b
            g = X*(b+p)/f
            a = (e+p)/(b+p)
            d = (3*b-e)/(b+p)
            H = 1+g+t*g*g*f
            return np.array([2*X, e-3*b, 2/f+t*(-3+2*d+(2+a)*g-2*t),
                g+(5-d-2*g)*v-4*a*v*v,
                (6-d+(a-2)*g-2*t-8*a*v)*L+24*a*v*v*(H+t/2)+6*g*(H-t/2),
                g, X**1.5*(e+p)*exp(h)/sqrt(f)]) * (p/((e+p)*g))
        finish = log(pc/end)
        assert finish > begin
        sol = solve_ivp(rhs,(begin,finish),init,method='DOP853',rtol=tol,atol=tol*1e-3)
        if not sol.success: raise RuntimeError(sol.message)
        init = sol.y[:,-1]
        begin = finish
    X,b,t,v,L,h,N = init
    R = UNIT*sqrt(X)
    c = X*b
    f = 1-2*c
    g = c/f
    xi = 1/c-1
    D = xi*xi-1
    lr = -log1p(-2*c)
    hk = 1.5*D*lr-3*xi+2*xi/D
    vk = 6+2/D-3*xi*lr
    U = -t*c
    det = vk-U*hk
    Lam = 8*(f*U/c**2+2*(1-c)/c)/(15*det)
    I = 1/((6*v/g+2)*c**3)
    Q = 1+8*c**4*(L/g+1+U*(1+1/c))/(5*det)
    y = np.array([R*c/raw.MSUN, R, Lam, I, Q, h, UNIT*N*exp(-h)/raw.MSUN])
    if not np.all(y>0): raise ArithmeticError(y)
    return y

@lru_cache(None)
def direct(tag, pc, tol):
    """Separate raw Hartle system and Hinderer tide with explicit density reset."""
    # The anchors stay at P1,P2. Only trim segments above this trial centre.
    core,jump = raw.build_core(X0,[P1,P2],P2,LAWS[tag],None,0,1.,False,None)
    stages = [(p,e) for p,e in core if p < pc*exp(-L0)]
    y,_ = raw.integrate(stages+MANTLE,pc,UNIT,X0,tag=='sharp',tol,jump)
    if abs(y[7]/y[2]-1) > 2e-8: raise ArithmeticError(y)
    return y[:7]

# These masses are inside all the respective overlaps (verified below).
MASS = (1.10,1.15,1.20,1.25,1.30,1.35,1.39956,
        *(i/40 for i in range(56,81)),2.020,2.0215)
TOL = 1.e-10
FINE = 1.e-12
P0 = raw.central(X0,.225)

def branch(tag):
    # The A coordinate is used only to label the reference pressure grid.
    # No central density on a changed law is forced to have the reference A.
    grid = sorted({P1,P2,*[raw.central(X0,a/1000) for a in range(225,560,5)],
                   *[p for p,_ in CORE[tag] if P0 < p < P2]})
    mass = [projected(tag,p,TOL)[0] for p in grid]
    dm = np.diff(mass)/np.diff(np.log(grid))
    m1 = projected(tag,P1,TOL)[0]
    print(tag, 'grid size',len(grid),'min DM/Dlogp %.6f'%min(dm),
          'masses at P0,P1,P2',*('%.10f'%m for m in (mass[0],m1,mass[-1])),flush=True)
    if min(dm)<=0 or not mass[0] < min(MASS) < 1.35 < m1 < 1.39956 < max(MASS) < mass[-1]:
        raise ArithmeticError('No common sampled rising branch for this mass grid')
    return grid,mass

def solve(tag, m, grid, run, tol):
    pg,mg = grid
    j = np.searchsorted(mg,m)
    lo,hi = pg[j-1:j+1]
    def err(p):
        return run(tag,p,tol)[0]-m
    if not err(lo)<0<err(hi): raise ArithmeticError((tag,m,'lost bracket'))
    pc = brentq(err,lo,hi,xtol=2e-14,rtol=2e-14)
    y = run(tag,pc,tol)
    if abs(y[0]-m)>2e-11: raise ArithmeticError(('mass residual',m,y[0]))
    return pc,y

def compare(tag, m, grids, run, tol):
    pc0,y0 = solve('sharp',m,grids['sharp'],run,tol)
    pc,y = solve(tag,m,grids[tag],run,tol)
    ppm = 1.e6*(y[1:]/y0[1:]-1)
    return dict(law=tag,region='below' if m<1.39956 else 'between',M_solar=m,
                pc_sharp_pt=pc0/X0,pc_alt_pt=pc/X0,
                max_mass_err=max(abs(y0[0]-m),abs(y[0]-m)),
                dR_m=1000*(y[1]-y0[1]),**{k+'_ppm':d for k,d in zip(F[1:],ppm)})

def summarize(rows,grids):
    largest = []
    cols = [k+'_ppm' for k in F[1:]]
    for tag in LAWS:
        if tag=='sharp': continue
        for region in ('between','below'):
            sub = [r for r in rows if r['law']==tag and r['region']==region]
            picks = []
            for field in cols+['dR_m']:
                row = max(sub,key=lambda r:abs(r[field]))
                picks.append(row)
                print('%7s %7s %11s %+13.6f at %.5f'%(tag,region,field,row[field],row['M_solar']))
            largest.extend((tag,m) for m in sorted(set(r['M_solar'] for r in picks)))
    print('Independent rebracketing and integration of',len(largest),'selected comparisons',flush=True)
    for tag,m in largest:
        test = compare(tag,m,grids,direct,FINE)
        orig = next(r for r in rows if r['law']==tag and r['M_solar']==m)
        changes = [abs(test[k]-orig[k]) for k in cols]
        print('%7s %.5f max change %.4g ppm, %.4g m'%(tag,m,max(changes),
                                               abs(orig['dR_m']-test['dR_m'])),flush=True)
        if max(changes)>.001: raise ArithmeticError(test)

def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Optional destination for a freshly computed CSV")
    opts = parser.parse_args()
    if not __debug__: raise RuntimeError('Assertions required')
    grids = {tag:branch(tag) for tag in LAWS}
    rows = []
    for tag in LAWS:
        if tag=='sharp': continue
        rows.extend(compare(tag,m,grids,projected,TOL) for m in MASS)
    print('Largest mass residual',max(r['max_mass_err'] for r in rows))
    summarize(rows,grids)
    if opts.output is None:
        return
    with opts.output.open('x',newline='') as f:
        out = csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        out.writeheader()
        for row in rows:
            out.writerow({k:v if isinstance(v,str) else '%.11g'%v for k,v in row.items()})

if __name__=='__main__':
    main()
