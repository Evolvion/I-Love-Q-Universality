"""Fresh proof of the profile implication. Read numerical control points only. No imports from project.
Each variable is pulled to [0,infinity] by a rational substitution. Certify the resulting
ordinary monomial coefficients, using integer arithmetic only after symbolic assembly.
"""
import ast, math
from collections import defaultdict, Counter
from pathlib import Path
from sympy.polys.rings import ring
from sympy.polys.domains import QQ as F
file=Path(__file__).with_name('material_rule.py')
controls={n.targets[0].id:ast.literal_eval(n.value) for n in ast.parse(file.read_text()).body
          if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name) and n.targets[0].id in ('LOW','HIGH')}
bounds=(0,F(1,40),F(2,25),F(1,4),F(1,2),1)
R,w,A,d=ring('w,A,d',F)
P=w**12
W=1-P
y=1-w
B=5+6*P
U=A*B/5
a=P*U/5
Z=U*W*(1-a)
def rates(b,n):
    # Multiplication by n P, giving the log radial rates of Z and u.
    zrate=(3*b-n)*(1+2*Z)*P
    urate=3*P*(n-b)-W*(1+2*a)*(5*b*(1-a)+n*U*P)
    ratio=zrate-(1-2*a)*urate # rate of ln((1-P)/P)
    # Return n P times D log((1-P)/P), 12 n P Dy, and n P B DlogA respectively.
    return ratio, w*W*ratio, B*(1-a)*urate+W*(B+6*P)*ratio
def qpair(inner):
    if inner:
        q0=w**4*(1+34*y)
        return q0, q0*(1+F(12,25)*y-y*y), 1+40*y
    q0=w**9*(1+9*w**4)
    return q0,q0,w**0
def contact(b,n,gamma):
    # nP Dr(log q_actual - log q_bound), times 12 gamma (1-a) b n, at q=b/n.
    # Also works at both sides of the discontinuous q bound.
    ratio,dy12,_=rates(b,n)
    adv=3*P*(n-b)
    residual=12*b*n*adv+dy12*(b.diff(w)*n-n.diff(w)*b)
    return gamma*(1-a)*residual-60*W*(1+2*a)*n*(b*(1-a)+n*a)**2
def barrier(name,i):
    l,h=bounds[i:i+2]
    s=(y-l)/(h-l)
    return sum(math.comb(4,j)*controls[name][4*i+j]*s**j*(1-s)**(4-j) for j in range(5))/100000
def as_int(p):
    scale=math.lcm(*(c.denominator for c in p.values()))
    return {k:int(c.numerator*(scale//c.denominator)) for k,c in p.items()}
def project(vals,lo,hi):
    deg=len(vals)-1
    D=math.lcm(lo.denominator,hi.denominator)
    a=int(D*lo);b=int(D*hi)
    result=[vals[-1]]
    for j in range(1,deg+1):
        nextrow=[0]*(j+1)
        for k,r in enumerate(result):
            nextrow[k]+=a*r
            nextrow[k+1]+=b*r
        h=vals[-1-j]*D**j
        if h:
            c=1
            for k in range(j+1):
                nextrow[k]+=h*c
                c=c*(j-k)//(k+1)
        result=nextrow
    return result
def reduce_dim(tensor,lo,hi):
    n=max(k[-1] for k in tensor)
    groups=defaultdict(lambda:[0]*(n+1))
    for k,v in tensor.items():groups[k[:-1]][k[-1]]=v
    out=[{} for _ in range(n+1)]
    for k,f in groups.items():
        for j,c in enumerate(project(f,lo,hi)):out[j][k]=c
    return out
cnt=Counter()
def test_univar(v,lo,hi,level=0):
    a=project(v,lo,hi)
    assert a[0]>0 or (not lo and a[0]==0)
    assert a[-1]>0 or (hi==1 and a[-1]==0)
    if min(a)>=0 and max(a)>0:
        cnt['accepted']+=1
        cnt['depth']=max(cnt['depth'],level)
        cnt['coefficients']+=len(a)
        cnt['positive']+=sum(c>0 for c in a)
        return
    assert level<10,(lo,hi,min(a))
    m=(lo+hi)*F(1,2)
    test_univar(v,lo,m,level+1)
    test_univar(v,m,hi,level+1)
def check(name,p,l,h,lmax=0,amax=F(21,50)):
    cnt[name]+=1
    if not lmax:p=p.compose(d,R.zero)
    for t in reduce_dim(as_int(p),0,lmax):
        for f in reduce_dim(t,F(1,8),amax):
            coeff=[f.get((k,),0) for k in range(1+max(key[0] for key in f))]
            test_univar(coeff,1-h,1-l)
for i,(l,h) in enumerate(zip(bounds,bounds[1:])):
    inner=h<=F(1,4)
    b0,bs,n=qpair(inner)
    for b0_,n_ in ((b0,n),(R.one,R.one)):
        rate,dy12,ab=rates(b0_,n_)
        if i in (0,3):
            check('coordinate',rate,l,F(1,4) if i==0 else 1,amax=F(9,16))
        for name,sgn in [('LOW',1),('HIGH',-1)]:
            v=barrier(name,i)
            # d/d ln r [A-v(w)]=A Dlog A+v'(w) Dy.
            res=(12*A*ab+B*v.diff(w)*dy12).compose(A,v)
            check('A face',sgn*res,l,h)
    if inner:
        # x=u/q > .0048 at contact, tested without u>=a relaxation.
        check('stiffness switch',(a*n-F(48,10000)*(1-a)*bs).compose(A,barrier('LOW',i)),l,h)
    check('density order',n-(1+W/5)*bs,l,h)
    for gam,dmax in ([(F(57,20),0),(F(31,10),F(2,25)),(F(77,20),F(1,5))] if inner else [(F(67,50),F(1,5))]):
        check('contact',contact(bs*(1+d*W),n,gam),l,h,dmax)
    print(i,cnt,flush=True)
w0=F(3,4)
inner=w0**4*F(19,22); outer=w0**9*(1+9*w0**4)
assert inner<outer<inner*F(423,400)
assert F(18*20,57)<F(952,100)-F(12,5)
assert F(134,100) > F(4,3)*(1+F(48,10000))
assert F(4,5)**4*F(39,45)>F(1,3)
assert max(controls['HIGH'])<42000 and min(controls['LOW'])>12500
assert controls['LOW'][0]<100000*F(25,99) and controls['HIGH'][0]>100000*F(25,77)
assert all(x<y for x,y in zip(controls['LOW'],controls['HIGH'],strict=True))
print('PASS, seam margin',inner*F(423,400)-outer,float(inner*F(423,400)-outer))
