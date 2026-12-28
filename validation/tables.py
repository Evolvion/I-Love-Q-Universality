"""Projected numerical validation. Read the distribution as data only.
Run python3 -B tables.py /path/to/lalsuite.whl --output /some/empty/directory
"""
import argparse
import collections
import csv
import gzip
import hashlib
import math
import os
from pathlib import Path
import subprocess
import tempfile
import zipfile

HERE = Path(__file__).resolve().parent
WHEEL = 'a1fcdb80d4f8a7ce0cd6059164fefc3ac5c0dcdfbf2fab2c752da1b5852ead8a'
INPUT = 'd77f6043b39d75fcf3b125b19d92bc70b5afff37fd7d17cc5f4ec5e70096777d'
FIELDS = 'mass radius C Lambda Ibar Qbar Amin Amax central margin wmin qmax cs2max steps seams'.split()
LABELS = 'SLY AP4 APR ENG H4 MPA1 MS1 ALF2 WFF1'.split()
MODES = ((40,1),(40,4),(160,4))
LIGHT = 2.99792458e10
CONV = (LIGHT/100)**2/6.67430e-11 * 1e-18


def predictor(L):
    s = (math.log(L)-5.5)/4
    return (math.exp(2.39094+s*(.98826+s*(.20513-.02903*s))),
            math.exp(1.55483+s*(1.26403+s*(-.01657+s*(-.10051+s*.04952)))))


def check_file(path, digest):
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f'Unexpected file digest for {path.name}')


def grid():
    path = HERE/'pressures.csv'
    check_file(path, INPUT)
    out = collections.defaultdict(list)
    with path.open() as file:
        for r in csv.DictReader(file):
            name, tag, pc = r['eos'],r['target'],float(r['pc'])
            out[name].append(('endpoint' if tag=='max' else 'fixed', tag, pc))
    for stars in out.values():
        for (_,t,p),(_,s,q) in zip(stars[:],stars[1:]):
            if s!='max' and abs(float(s)-float(t)-.2)<1e-8:
                stars.append(('between', t+'-'+s, math.sqrt(p*q)))
    return out


def rows(content):
    result=[]
    dropped=0
    for line in gzip.decompress(content).decode('latin1').splitlines():
        v=line.replace(',',' ').split()
        if not v or v[0].startswith('#'):
            continue
        try:
            float(v[0])
        except ValueError:
            continue
        if len(v)==2:
            p,e=float(v[0])*CONV,float(v[1])*CONV
        elif len(v)==9:
            p,e=float(v[3])/(LIGHT**2*1e15),float(v[2])/1e15
        else:
            raise ValueError('column count')
        if p<=0 or (result and p<=result[-1][0]*(1+1e-13)):
            dropped+=1
            continue
        if not math.isfinite(p+e) or e<=0:
            raise ValueError('invalid table value')
        result.append((p,e))
    return result,dropped


def interpolate(raw,per):
    p0,e0=raw[0]
    yield (0.,e0-p0)
    for (p,e),(q,f) in zip(raw,raw[1:]):
        n=max(1,math.ceil(math.log10(q/p)*per))
        yield p,e
        for j in range(1,n):
            yield p*(q/p)**(j/n), e*(f/e)**(j/n)
    yield raw[-1]


def batch(exe, raw, stars, per):
    pts=list(interpolate(raw,per))
    tests=[(p,k) for _,_,p in stars for n,k in MODES if n==per]
    body=[f'{len(pts)} {len(tests)}']+[f'{p} {e}' for p,e in pts]+[f'{p} {k}' for p,k in tests]
    result=subprocess.run([exe],input='\n'.join(body)+'\n',text=True,
                          capture_output=True,check=True)
    lines=result.stdout.splitlines()
    if len(lines)!=len(tests):
        raise RuntimeError('missing rows')
    out={}
    for key,line in zip(tests,lines):
        status,*data=line.split()
        ans={'status':status}
        if status=='ok':
            ans.update(zip(FIELDS,map(float,data),strict=True))
            i,q=predictor(ans['Lambda'])
            ans.update(eI=i/ans['Ibar']-1,eQ=q/ans['Qbar']-1)
        out[key]=ans
    return out


def raw_screen(o):
    reasons=[]
    if o['Amin']<1/8:reasons.append('A_low')
    if o['Amax']>9/16:reasons.append('A_high')
    if o['margin']<0:reasons.append('density_floor')
    if o['qmax']>1+1e-8:reasons.append('q_high')
    if o['seams']!=1:reasons.append('crossings')
    return '+'.join(reasons) or 'inside'


def classify(o,c):
    if o['status']!='ok' or c['status']!='ok':
        return 'unresolved'
    def verdict(z):
        return raw_screen(z)=='inside'
    if verdict(o)!=verdict(c):
        return 'unresolved'
    # Guard for boundary contacts. Clear exclusions have priority.
    distances=[o['Amin']-.125,.5625-o['Amax'],o['margin']]
    guard=[max(2e-7,4*abs(o[k]-c[k])) for k in ('Amin','Amax','margin')]
    if any(v < -g for v,g in zip(distances,guard)) or o['qmax']>1+1e-7:
        return 'outside'
    if all(v>g for v,g in zip(distances,guard)) and verdict(o):
        return 'inside'
    return 'unresolved'


def evaluate(wheel,exe):
    groups=grid()
    with zipfile.ZipFile(wheel) as z:
        files={f.split('EOS_')[-1].split('.dat')[0]:f for f in z.namelist()
               if 'LALSimNeutronStarEOS_' in f and f.endswith('.dat.gz')}
        if len(files)!=146 or set(files)!=set(groups):
            raise RuntimeError('table inventory mismatch')
        for eos in sorted(groups):
            data,dropped=rows(z.read(files[eos]))
            stars=groups[eos]
            primary=batch(exe,data,stars,40)
            sensitivity=batch(exe,data,stars,160)
            for tag,target,p in stars:
                c,o,s=primary[p,1],primary[p,4],sensitivity[p,4]
                row=dict(eos=eos,group=tag,target=target,pc=p,
                         other=int(not any(k in eos for k in LABELS)),dropped=dropped)
                row.update(o)
                row['coarse_status']=c['status']
                row['dense_status']=s['status']
                row['screen']=classify(o,c)
                if o['status']=='ok':
                    row['reason']=raw_screen(o)
                    row['passI']=int(abs(o['eI'])<.0055)
                    row['passQ']=int(abs(o['eQ'])<.0099)
                    row['passBoth']=min(row['passI'],row['passQ'])
                    row['causal_segments']=int(o['cs2max']<=1+1e-8)
                    for version,x in [('coarse',c),('dense',s)]:
                        if x['status']!='ok':continue
                        row[version+'_rel']=max(abs(x[k]/o[k]-1)
                             for k in ('mass','radius','Lambda','Ibar','Qbar'))
                        row[version+'_error_drift']=max(abs(x[k]-o[k]) for k in ('eI','eQ'))
                        row[version+'_screen']=raw_screen(x)
                        row[version+'_pass']=int(abs(x['eI'])<.0055 and abs(x['eQ'])<.0099)
                        row[version+'_eI']=x['eI']
                        row[version+'_eQ']=x['eQ']
                yield row


def write_csv(path,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('wheel',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    check_file(args.wheel,WHEEL)
    args.output.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as td:
        exe=Path(td)/'solve'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-Wall','-Wextra',
                        '-fno-fast-math','-ffp-contract=off',HERE/'projected.cpp','-o',exe],check=True)
        result=list(evaluate(args.wheel,exe))
    write_csv(args.output/'tables.csv',result)
    for group in ('fixed','between','endpoint'):
        rows=[r for r in result if r['group']==group]
        print(group, len(rows), collections.Counter((r['screen'],r.get('passBoth')) for r in rows))
        ok=[r for r in rows if r['status']=='ok']
        for k in ('eI','eQ','coarse_rel','dense_rel'):
            vals=[r for r in ok if k in r]
            if vals:
                worst=max(vals,key=lambda r:abs(r[k]))
                print(k, worst['eos'],worst['target'],worst[k])
        print('status',collections.Counter(r['status'] for r in rows))


if __name__=='__main__':
    main()
