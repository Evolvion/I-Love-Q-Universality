"""Reproduce the causal pressure-law stress test with Python 3.10+ and a C++17 compiler."""
import csv
from collections import Counter
import gzip
import io
from itertools import product
from math import expm1, log
from pathlib import Path
import subprocess
import tempfile

from crosscheck import projected

ROOT = Path(__file__).resolve().parent
LIMITS = (.0055, .0099)
WIDTHS = (0., .02, .4)
KINDS = ('sharp', 'narrow', 'wide')
FIELDS = ('Amin', 'Amax', 'gap', 'y_gap', 'steps', 'crossings', 'C', 'Lambda', 'I', 'Q')

def errors(v):
    # Frozen UNIFIED.md decimals. True responses in the denominators.
    s = (log(v['Lambda']) - 5.5) / 4
    i = 2.39094 + s*(.98826 + s*(.20513 - .02903*s))
    q = 1.55483 + s*(1.26403 + s*(-.01657 + s*(-.10051 + .04952*s)))
    return expm1(i - log(v['I'])), expm1(q - log(v['Q']))

def solve(cases, level):
    text = ''.join(' '.join(map(str, (level, *case[1:])))+'\n' for case in cases)
    lines = subprocess.run([exe], input=text, capture_output=True, check=True,
                           text=True).stdout.splitlines()
    assert len(lines) == len(cases)
    return [dict(zip(FIELDS, map(float, line.split()), strict=True))
            if line != 'unresolved' else None for line in lines]

def gaps(r):
    return r['Amin'] - .125, .5625 - r['Amax'], r['gap']

def catalogue():
    cases = [('control', k, k, p, 0., 0., 0.) for k,p in product(
        (1,1.5,2,3,4,6,8,12,16), (.03,.05,.06,.073,.09,.12,.16,.22,.3,.42,.6,.85,1.2,1.6))]
    grid = product((1,3,6), (1,2,4,8), (.04,.075,.11,.16,.24,.36,.55,.85,1.3),
                   (.02,.1,.3,.6,.85,.96,.995), (.01,.05,.2,.6,1.5,3), zip(KINDS, WIDTHS))
    cases += [(name,ko,ki,pc,f,j,w) for ko,ki,pc,f,j,(name,w) in grid]
    # Stress both sides of the profile boundary. Only background margins enter the bisection.
    families = [(ko,ki,pc,f,w) for (ko,ki,pc),f,w in product(
        ((1,1,.13),(3,2,.22),(3,4,.3),(1,1,.36)), (.1,.3,.6,.85,.96,.995), WIDTHS)]
    def test(js):
        batch = [('edge',ko,ki,pc,f,j,w) for (ko,ki,pc,f,w),j in zip(families,js)]
        results = solve(batch, 1)
        if not all(results):
            raise RuntimeError('Unresolved boundary design')
        return [min(gaps(v)) >= 0 for v in results]
    lo = [1.e-5]*len(families)
    hi = [3.]*len(families)
    assert all(test(lo)) and not any(test(hi)), 'Boundary bracket failure'
    for _ in range(25):
        mid = [(a+b)/2 for a,b in zip(lo,hi)]
        for idx,inside in enumerate(test(mid)):
            (lo if inside else hi)[idx] = mid[idx]
    for (ko,ki,pc,f,w),a,b in zip(families,lo,hi):
        for factor in (.99,1.01):
            cases.append(('edge',ko,ki,pc,f,factor*(a+b)/2,w))
    return cases

def classify(a,b):
    if not a or not b:
        return 'unresolved','integration'
    if any(abs(log(a[k]/b[k])) > 1e-5 for k in ('C','Lambda','I','Q')):
        return 'unresolved','convergence'
    ga,gb = gaps(a),gaps(b)
    flags = []
    for name,x,y,tol in zip(('low','high','density'),ga,gb,(5e-6,5e-6,5e-5)):
        if max(x,y) < -tol:
            flags.append(name)
    if flags:
        return 'excluded','+'.join(flags)
    if min(ga[0],gb[0],ga[1],gb[1]) <= 5e-6 or min(ga[2],gb[2]) <= 5e-5:
        return 'unresolved','border'
    if a['crossings'] != 1 or b['crossings'] != 1:
        return 'unresolved','seam'
    return 'inside','sampled'

def validate(cases):
    old,now = (solve(cases, l) for l in (0,1))
    levels = [1]*len(cases)
    for level in (2,3):
        targets = set()
        groups = {}
        for i,(case,a,b) in enumerate(zip(cases,old,now)):
            cls,why = classify(a,b)
            if cls=='unresolved':
                targets.add(i)
            if not b:
                continue
            e = errors(b)
            if level==2 and (case[0]=='edge' or min(map(abs,gaps(b)))<.0005 or
                             any(abs(x) >= lim-.00005 for x,lim in zip(e,LIMITS))):
                targets.add(i)
            if a and any(abs(abs(x)-lim)<max(1e-8,5*abs(x-y)) for x,y,lim in
                         zip(e,errors(a),LIMITS)):
                targets.add(i)
            groups.setdefault((case[0],cls),[]).append((i,e))
            if why=='density':
                groups.setdefault(('density',cls),[]).append((i,e))
        # Refine the extrema in each family and membership category.
        for group in groups.values():
            for n in (0,1):
                targets.update(i for i,e in sorted(group,key=lambda p: -abs(p[1][n]))[:5])
        ids = sorted(targets)
        for i,v in zip(ids,solve([cases[i] for i in ids],level)):
            old[i],now[i],levels[i] = now[i],v,level
    rows = []
    for i,(case,a,b,l) in enumerate(zip(cases,old,now,levels)):
        cls,reason = classify(a,b)
        row = dict(zip(('family','ko','ki','pc','f','jump','width'),case))
        row.update(id=i+1,status=cls,reason=reason,level=l)
        if reason not in ('integration','convergence'):
            row.update(b)
            row['errI'],row['errQ'] = errors(b)
            row['changeI'],row['changeQ'] = [abs(x-y) for x,y in zip(errors(a),errors(b))]
            for k,lim in zip(('I','Q'),LIMITS):
                e = abs(row['err'+k])
                tol = max(1e-9,5*row['change'+k])
                row['test'+k] = 'border' if abs(e-lim)<=tol else ('fail' if e>=lim else 'pass')
        rows.append(row)
    return rows

def save(rows):
    names = list(dict.fromkeys(k for row in rows for k in row))
    stream = io.StringIO()
    writer = csv.DictWriter(stream,names,lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    # Compare categorical results without overwriting the archived run.
    with gzip.open(ROOT/'cases.csv.gz', 'rt') as original:
        old=list(csv.DictReader(original))
    fresh=list(csv.DictReader(io.StringIO(stream.getvalue())))
    if len(old)!=len(fresh) or len(old)!=13878:
        raise ValueError('Changed stress catalogue size')
    for a,b in zip(old,fresh):
        for key in ('id', 'testI', 'testQ', 'reason', 'status'):
            if a[key]!=b[key]: raise ValueError((key,a,b))
    def summarize(label,group):
        valid = [r for r in group if 'errI' in r]
        if not valid:
            print(label,len(group),'unresolved' if group else '')
            return
        stats = []
        for k in ('I','Q'):
            vals = [abs(r['err'+k]) for r in valid]
            counts = Counter(r['test'+k] for r in valid)
            top = max(valid,key=lambda r:abs(r['err'+k]))
            stats.append(f"{k} fail/border {counts['fail']}/{counts['border']}, "
                         f"max {max(vals)*100:.6f}% id {top['id']}, "
                         f"change {top['change'+k]:.2g}, >=1% {sum(v>=.01 for v in vals)}")
        missed = sum('fail' in (v['testI'],v['testQ']) for v in valid)
        print(label,len(group),len(valid),'either failure',missed,' | '.join(stats))
    print('Sampled profile screen', Counter(r['status'] for r in rows))
    print('Reasons',Counter(r['reason'] for r in rows))
    print('Final refinement',Counter(r['level'] for r in rows))
    summarize('all',rows)
    summarize('density only',[r for r in rows if r['reason']=='density'])
    summarize('C window',[r for r in rows if .1 <= r.get('C',0) <= 9/34])
    summarize('Lambda enclosure',[r for r in rows if 4.61 <= r.get('Lambda',0) <= 26696])
    for status in ('inside','excluded','unresolved'):
        summarize(status,[r for r in rows if r['status']==status])
    for name in ('control',*KINDS,'edge'):
        family = [r for r in rows if r['family']==name]
        print(name,Counter(r['status'] for r in family))
        summarize(name,family)
        summarize(name+' inside',[r for r in family if r['status']=='inside'])

    # Reintegrate extrema with projected variables and independent pressure recovery.
    ids = set()
    for field in ('family','status','reason'):
        for label in sorted({r[field] for r in rows}):
            group = [r for r in rows if r[field]==label and 'errI' in r]
            if group:
                for k in ('I','Q'):
                    ids.add(max(group,key=lambda r:abs(r['err'+k]))['id'])
    worst = {k:0. for k in ('C','Lambda','I','Q')}
    for i in sorted(ids):
        row = rows[i-1]
        for k,v in projected(row).items():
            worst[k]=max(worst[k],abs(v/row[k]-1))
    print('Independent projected check',sorted(ids),'max relative changes',worst)
    if max(worst.values()) > 1e-5:
        raise RuntimeError('Independent solver mismatch')

if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp)/'solve'
        subprocess.run(['c++','-std=c++17','-O3','-fno-fast-math','-ffp-contract=off',
                        str(ROOT/'solve.cpp'),'-o',str(exe)],check=True)
        save(validate(catalogue()))
