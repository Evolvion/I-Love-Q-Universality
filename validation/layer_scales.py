"""Relate the pressure width of SLy22 to its radii, redshift and gravity.

Use the wide-layer parameter proposal. The numerical integration here checks
the physical scales. The uniform error enclosures for the matching solution
are in the separate verification of Section S10.
"""
from fractions import Fraction as F
from math import exp, log, sqrt
from scipy.integrate import solve_ivp, quad
from independent_layer import ROOT, mantle, central, build_core, integrate

def scales(pc, pcs, path, tol):
    x,unit,outer = mantle('SLy')
    stages,jump = build_core(x,pcs,pc,path,None,0,1.,False,None)
    outputs,reference = integrate(stages+outer,pc,unit,x,False,tol,jump)
    # Integrate only the background, using pressure as coordinate.
    eps = stages[0][1](pc)[0]
    p0 = pc*(1-1.e-10)
    r2 = 2*(pc-p0)/((eps+pc)*(eps/3+pc))
    state = [r2,eps/3,0.,0.]
    for stop,eos in stages:
        layer = stop == x
        if layer:
            r_i = unit*sqrt(state[0])
            p_i = p0
            state[2:] = [0.,0.]
        def rhs(p,y):
            X,h,_,_ = y
            rho = eos((p_i-p)/(p_i-x))[1] if layer else eos(p)[0]
            f = 1-2*X*h
            g = X*(h+p)/f
            c = -1/((rho+p)*g)
            return [2*X*c,(rho-3*h)*c,g*c,c]
        sol = solve_ivp(rhs,(p0,stop),state,method='DOP853',rtol=tol,atol=.001*tol)
        if not sol.success: raise RuntimeError(sol.message)
        state=list(sol.y[:,-1])
        p0=stop
    r_o = unit*sqrt(state[0])
    width = 1000*(r_o-r_i)
    dh = quad(lambda u:eos(u)[3]/sum(eos(u)[:2]),0,1,epsabs=1.e-14)[0]
    dlog = log(r_o/r_i)
    if max(abs(dh-state[2]), abs(dlog-state[3]))>2.e-10 or abs(width-reference)>2.e-5:
        raise ArithmeticError('Hydrostatic identity or radial integration failed')
    M,R = outputs[:2]
    return (M,R,r_i,r_o,width,width/(10*R),dlog,dh/dlog,exp(dh),dh)

if __name__ == '__main__':
    a=F(19,500)
    w=F(11,50)
    Eprime=F(5,19)*(F(11,10)+a)/a
    wmin=F(1,10)/(a*(20-Eprime))
    if wmin != F(38,175) or wmin >= w: raise ArithmeticError('Invalid taper')
    print('Minimum width for this taper',wmin,'chosen',w,'minimum cs^2 on taper',float(1/(Eprime+F(1,10)/(a*w))))
    path = ROOT/'theory'/'mechanism'/'layers'/'SLy22.txt'
    pcs = [central(float(a),A) for A in (.312,.560)]
    print('M/Msun R_km r_in_km r_out_km thickness_m percent_R ln_r_ratio mean_g clock_ratio enthalpy_drop')
    for tol in (2e-10,2e-12):
        pair = [scales(p,pcs,path,tol) for p in pcs]
        for row,d in zip(pair,(238.541,125.272)):
            if abs(row[4]-d)>.001: raise ArithmeticError('Width outside the SLy22 reference interval')
            print(*(f'{v:.10g}' for v in row))
        if abs(pair[0][-1]-pair[1][-1])>1e-12: raise ArithmeticError('Material mismatch')
        print('Ratio of widths',pair[0][4]/pair[1][4])
