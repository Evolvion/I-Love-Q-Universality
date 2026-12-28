"""Verify profile membership of the polygonal table models, at fixed p_c.
Keep numerical and interval decisions separate. Retry only unresolved stars.
"""
import argparse
from collections import Counter
import csv
import hashlib
import os
from pathlib import Path
import subprocess as sp
import tempfile
import zipfile

import tables
HERE=Path(__file__).resolve().parent


def check(exe,eos,pts,stars,top,start=1):
    laws=''.join(f'{p!r} {e!r}\n' for p,e in pts)
    digest=hashlib.sha256(laws.encode()).hexdigest()
    pending=stars[:]
    result={}
    for level in [1,2,4,8,16]:
        if level<start:continue
        if not pending or level>top:
            break
        body=f'{len(pts)} {len(pending)}\n'+laws+''.join(f'{p!r}\n' for _,_,p in pending)
        run=sp.run([exe,str(level)],text=True,input=body,capture_output=True,check=True)
        for star,s in zip(pending,run.stdout.splitlines(),strict=True):
            group,tag,p=star
            state,cause,low,high,steps=s.split()
            result[tag]=dict(eos=eos,group=group,target=tag,pc=p,profile=state,
                             cause=cause,p_low=low,p_high=high,steps=steps,level=level,law_sha256=digest)
        pending=[s for s in pending if result[s[1]]['profile']=='unresolved']
    return [result[tag] for _,tag,_ in stars]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('wheel',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--max-level',type=int,choices=[1,2,4,8,16],default=8)
    parser.add_argument('--refined',action='store_true',help='Order 6 and a smaller step cap throughout')
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    tables.check_file(args.wheel,tables.WHEEL)
    groups=tables.grid()
    results=[]
    with tempfile.TemporaryDirectory() as td,zipfile.ZipFile(args.wheel) as z:
        exe=Path(td)/'enclose'
        sp.run([os.environ.get('CXX','c++'),*(['-DREFINE'] if args.refined else []),
                '-O3','-std=c++17','-Wall','-Wextra',
                '-fno-fast-math','-ffp-contract=off',HERE/'enclose.cpp','-o',exe],check=True)
        names={f.split('EOS_')[-1].split('.dat')[0]:f for f in z.namelist()
               if 'LALSimNeutronStarEOS_' in f and f.endswith('.dat.gz')}
        if sorted(names)!=sorted(groups):raise ValueError('table names differ')
        for eos in sorted(groups):
            pts=list(tables.interpolate(tables.rows(z.read(names[eos]))[0],40))
            results.extend(check(exe,eos,pts,groups[eos],max(2,args.max_level) if args.refined
                                 else args.max_level,2 if args.refined else 1))
    tables.write_csv(args.output/('refined.csv' if args.refined else 'certificates.csv'),results)
    for group in ('fixed','between','endpoint'):
        sample=[r for r in results if r['group']==group]
        print(group,Counter(r['profile'] for r in sample),Counter(r['cause'] for r in sample))
    print('levels',Counter(r['level'] for r in results))
    if (args.output/'tables.csv').exists():
        with (args.output/'tables.csv').open() as f:
            primary={(r['eos'],r['target']):r for r in csv.DictReader(f)}
        for r in results:
            other=primary[r['eos'],r['target']]
            if r['profile']!='unresolved' and r['profile']!=other['screen']:
                print('screen disagreement',r['eos'],r['target'],other['screen'],r['profile'])
            if r['profile']=='inside' and other['passBoth']!='1':
                raise ValueError(f'Check possible discrepancy for {r}')


if __name__=='__main__':
    main()
