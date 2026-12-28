"""Exact symbolic check of the C++ rate formulas, including the cleared residuals.

Only the scalar expressions between the named source markers are read.
Requires SymPy. There is no compilation or evaluation of source code.
"""
import ast
import re
from pathlib import Path
import sympy as sy

HERE=Path(__file__).resolve().parent


def part(text,a,b):
    if text.count(a)!=1 or b not in text.split(a,1)[1]:
        raise ValueError(f'expected source markers {a!r}, {b!r}')
    return text.split(a,1)[1].split(b,1)[0]


def expression(expr,env):
    # The grammar deliberately omits general Python call and attribute access.
    def walk(v):
        if isinstance(v,ast.Name):
            return env[v.id]
        if isinstance(v,ast.Constant) and type(v.value) in (float,int):
            return sy.Rational(str(v.value))
        if isinstance(v,ast.UnaryOp) and isinstance(v.op,ast.USub):
            return -walk(v.operand)
        if isinstance(v,ast.Subscript) and isinstance(v.value,ast.Name) and v.value.id=='v':
            return env['v'][int(walk(v.slice))]
        if isinstance(v,ast.BinOp):
            x,y=walk(v.left),walk(v.right)
            if isinstance(v.op,ast.Add):return x+y
            if isinstance(v.op,ast.Sub):return x-y
            if isinstance(v.op,ast.Mult):return x*y
            if isinstance(v.op,ast.Div):return x/y
        if isinstance(v,ast.Call) and isinstance(v.func,ast.Name) and not v.keywords:
            args=list(map(walk,v.args))
            if v.func.id=='rat' and len(args)==2:return args[0]/args[1]
            if v.func.id=='P' and len(args)==1:return args[0]
        if isinstance(v,ast.Tuple):return list(map(walk,v.elts))
        raise ValueError(ast.dump(v))
    return walk(ast.parse('('+expr.strip()+')',mode='eval').body)


def assignments(body,env):
    for line in body.split(';'):
        line=re.sub(r'^[TP] ','',line.strip())
        for stmt in re.split(r',(?=[a-zA-Z0-9_]+=)',line):
            if not stmt:continue
            k,expr=stmt.split('=',1)
            env[k.strip()]=expression(expr,env)


def equal(x,y,label):
    if sy.cancel(sy.together(x-y))!=0:
        raise ArithmeticError(label)


def radial(z,P,A,t,eta,B):
    # Variables in PROOF.md, with P=4 pi r^2 p and A=4 pi r^2 eps.
    f=1-2*z
    s=z+P
    g=s/f
    a,b=(A+P)/s,P/s
    alpha=(A+P)/f
    U=-t*s
    Ds=A-z+2*P-(A+P)*g
    Dg=Ds/f+2*g*(A-z)/f
    # Start with homogeneous and inhomogeneous Hartle equations. At the point
    # of evaluation add a multiple of the homogeneous pair to set h2=0.
    # This leaves B and its derivative unchanged. Normalize N=1 there.
    Y=a+2*b-2-2*g-2*U/s
    DU=-2*g-U*Y
    Dt=-(DU+t*Ds)/s
    De=-eta*eta-3*eta+alpha*(4+eta)
    m,n=2*alpha/3,eta**2/6
    Dh2=-2*B/s+g*(m+n)+(m-n)/(2*s)
    Dv2=(1+g)*(m+n)
    DB=Dv2-U*Dh2-B*(2-2*alpha+2*eta)
    return list(map(sy.factor,(Dg,Dt,De,DB)))


def transition():
    names='S h t e b hd N R s p dp rho de'
    S,h,t,e,b,l,N,r,s,p,dp,rho,de=sy.symbols(names)
    state=dict(zip(names.split(),[S,h,t,e,b,l,N,r,s,p,dp,rho,de]))
    text=(HERE/'transition/bridge.hpp').read_text()
    assignments(part(text,'auto [S,h,t,e,b,hd,N,R]=y;','return {'),state)
    rhs=expression(part(text,'Vec<T> flow(', 'Vec<B> initial(').split('return {')[1].split('};')[0],state)
    X=s*S
    z=X*h
    H,U=rho+p,h+p
    f=1-2*z
    g=X*U/f
    K=s*dp/(g*H)
    _,Dt,Deta,DB=radial(z,X*p,X*rho,t,X*e,X*b)
    # W from RADIAL.md, R=H W. Use the zero-frequency radial equation.
    W=r/H
    DW=de/(dp*H)+(-3+(X*rho-z)/f+3*g)*W+H*(g*g+4*g-2*X*p/f)*W**2
    expected=[(2*K-1)*S,K*(rho-3*h),K*Dt,K*(Deta/X-2*e),K*(DB/X-2*b),
              K*g/s-l,K*(H+(-g+(z-X*rho)/f-3)*N),K*H*DW-s*(dp+de)*W]
    for i,(a,b0) in enumerate(zip(rhs,expected,strict=True)):
        equal(a,b0,f'core flow {i}')
    state['l']=l
    state['v']=sy.symbols('v0:8')
    residual=(HERE/'transition/defect.hpp').read_text()
    assignments(part(residual,'*P(B(1)/d.ds);','return {'),state)
    numerators=expression(part(residual,'    return {\n','    };'),state)
    D=H*U
    k=S*D
    scales=[D,k,k*U,k,k*f,H,k,k*f]
    for i,(a,c,q) in enumerate(zip(rhs,numerators,scales,strict=True)):
        equal(c,q*(state['v'][i]-a),f'cleared residual {i}')
    print('PASS  eight pressure rates and all eight polynomial residuals')


def profile():
    # r=1-y, R=r^12, rk=r^k. Substitute alpha for A via the inverse map.
    w,P,rk,m,n,alpha,t,v,L=sy.symbols('w P rk m n alpha t v L')
    a=25*alpha/(P*(5+6*P))
    state=dict(r=w,R=P,W=1-P,m=m,n=n,a=a,t=t,v=v,L=L)
    text=(HERE/'profile/verify.cpp').read_text()
    assignments('P base=5+6*R'+part(text,'P base=5+6*R','auto [k,m,n]'),state)
    # Compare endpoint scalings for every integer exponent k simultaneously.
    body=part(text,'        P rK=','    }\n    P tide(')
    body='P rK='+body
    for line in ['check.require(F,"outward coordinate");']:
        body=body.replace(line,'')
    for key,val in [('power(r,k)','rk'),('power(r,12-k)','R/rk'),('power(r,11-k)','R/(r*rk)')]:
        if body.count(key)!=1:raise ValueError(key)
        body=body.replace(key,val)
    state['rk']=rk
    assignments(body,state)
    Y=state['Y']
    DA=state['A']
    DT=expression(part(text,'tide(const P& t)const{return ',';}'),state)
    DV=expression(part(text,'drag(const P& v)const{return ',';}'),state)
    loaded=part(text,'const P& L)const{','    }')
    assignments(loaded.split('return ')[0],state)
    DL=expression(loaded.split('return ')[1].split(';')[0],state)

    q=m*rk/n
    u=alpha/(1-alpha)
    Z=5*alpha*(1-alpha)*(1-P)/P
    z=Z/(1+2*Z)
    g=Z*(1+3*u)
    eta=g/v
    B=L*g/(36*v*v)
    scale=n*P/(w*rk)*(5+6*P)*(1+2*alpha)
    du=3*(1-q)-g*(q+u)/u
    dlog=(3*q-1)*(1+2*Z)+(2*alpha-1)*du
    equal(Y,scale*w*(1-P)*dlog/12,'radial coordinate')
    equal(DA,scale*a*((1-alpha)*du+(1-P)*(1+6*P/(5+6*P))*dlog),'A coordinate')
    dg,dt,de,db=radial(z,3*z*u,3*z*q,t,eta,B)
    dv=sy.cancel(v*(dg/g-de/eta))
    equal(DT,scale*dt,'tidal coordinate')
    equal(DV,scale*dv,'rotation rate')
    equal(DL,scale*(1+2*Z)*(36*v*v*db/g+L*(2*dv/v-dg/g)),'quadrupole rate')
    print('PASS  TOV and projected Hartle equations give all five scaled profile rates')


if __name__=='__main__':
    transition()
    profile()
