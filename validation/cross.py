"""Re-evaluate all three groups with an independent, unprojected solver."""
import csv
import gzip
import math
import os
from pathlib import Path
import subprocess
import tempfile
import zipfile
from argparse import ArgumentParser

import tables

HERE = Path(__file__).resolve().parent
UNIT = 2.99792458e8**2 / 6.67430e-11 * 1.e-3 / 1.e15
CC = 2.99792458e10**2 * 1.e15
OBS = ['mass', 'Rkm', 'Lambda', 'Ibar', 'Qbar']
EXTRA = ['Lambda_y', 'steps']


def knots(data, per_decade=40):
    """Match the archived log-log resampling followed by linear epsilon(p).

    Two columns are pressure and energy density in geometric m^-2. In extended
    tables columns three and four give mass density in g/cm^3 and pressure in
    dyn/cm^2. Here both are converted to units of 10^15 g/cm^3 times c^2.
    """
    raw = []
    for line in gzip.decompress(data).decode('latin1').splitlines():
        cells = line.replace(',', ' ').split()
        if len(cells) < 2 or cells[0].startswith('#'):
            continue
        try:
            if len(cells) == 2:
                p, e = float(cells[0])*UNIT, float(cells[1])*UNIT
            else:
                p, e = float(cells[3])/CC, float(cells[2])/1.e15
        except (ValueError, IndexError):
            continue
        if p > 0 and (not raw or p > raw[-1][0]*(1+1.e-13)):
            if e <= 0 or not math.isfinite(p+e):
                raise ValueError('bad_table_row')
            raw.append((p, e))
    if len(raw) < 2:
        raise ValueError('insufficient_knots')
    points = []
    logs = [(math.log(p), math.log(e)) for p, e in raw]
    for (p0,e0),(p1,e1) in zip(logs,logs[1:]):
        k = max(1,math.ceil((p1-p0)/math.log(10)*per_decade))
        for j in range(k):
            a = j/k
            points.append((math.exp(p0+a*(p1-p0)),math.exp(e0+a*(e1-e0))))
    points.append((math.exp(logs[-1][0]),math.exp(logs[-1][1])))
    # Same unit-slope continuation to zero as the source model. At the first
    # nonincreasing density interval truncate at its lower-pressure boundary.
    first_p, first_e = points[0]
    accepted = [(0.,first_e-first_p)]
    for p,e in points:
        if e <= accepted[-1][1] or p <= accepted[-1][0]:
            return accepted, True
        accepted.append((p,e))
    return accepted, False


def solve(exe, payload, level, nstars):
    raw = subprocess.run([str(exe), str(level)], input=payload, text=True,
                         check=True, stdout=subprocess.PIPE).stdout.splitlines()
    if len(raw) != nstars:
        raise RuntimeError('solver output count differs from requested input count')
    return [s.split() for s in raw]


def compare(wheel,exe,rows):
    groups=tables.grid()
    with zipfile.ZipFile(wheel) as z:
        names={f.split('EOS_')[-1].split('.dat')[0]:f for f in z.namelist()
               if 'LALSimNeutronStarEOS_' in f and f.endswith('.dat.gz')}
        for eos in sorted(groups):
            raw=z.read(names[eos])
            pts,cut=knots(raw)
            if cut:
                raise ValueError(f'{eos} requires a cutoff')
            stars=groups[eos]
            payload=(f'{len(pts)} {len(stars)}\n'
                     + ''.join(f'{p!r} {e!r}\n' for p,e in pts)
                     + ''.join(f'{p!r}\n' for _,_,p in stars))
            coarse=solve(exe,payload,2,len(stars))
            fine=solve(exe,payload,4,len(stars))
            exact=list(tables.interpolate(tables.rows(raw)[0],40))
            direct=solve(exe,f'{len(exact)} {len(stars)}\n'
                        + ''.join(f'{p!r} {e!r}\n' for p,e in exact)
                        + ''.join(f'{p!r}\n' for _,_,p in stars),4,len(stars))
            for (group,tag,p),lo,src,hi in zip(stars,coarse,fine,direct,strict=True):
                key=eos,tag
                primary=rows.pop(key)
                if float(primary['pc'])!=p or primary['group']!=group:
                    raise ValueError(f'mismatched case {key}')
                if primary['status']!='ok' or lo[0]!='ok' or hi[0]!='ok' or src[0]!='ok':
                    raise ValueError(f'failed solve {key}')
                out=dict(eos=eos,group=group,target=tag,pc=p)
                out.update(zip(OBS+EXTRA,map(float,hi[1:]),strict=True))
                out['refinement']=max(abs(float(w)/float(v)-1) for w,v in zip(src[1:6],lo[1:6]))
                out['parser_rel']=max(abs(out[k]/float(v)-1) for k,v in zip(OBS,src[1:]))
                out['tide_rel']=abs(out['Lambda_y']/out['Lambda']-1)
                for k in OBS:
                    out['rel_'+k]=out[k]/float(primary['radius' if k=='Rkm' else k])-1
                i,q=tables.predictor(out['Lambda'])
                out['passBoth']=int(abs(i/out['Ibar']-1)<.0055 and abs(q/out['Qbar']-1)<.0099)
                if int(primary['passBoth'])!=out['passBoth']:
                    raise ValueError(f'target verdict disagreement {key}')
                yield out
    if rows:
        raise ValueError('unused primary results')


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('wheel',type=Path)
    parser.add_argument('--output',type=Path,required=True,help='directory containing tables.csv')
    args=parser.parse_args()
    tables.check_file(args.wheel,tables.WHEEL)
    with (args.output/'tables.csv').open() as f:
        rows={(r['eos'],r['target']):r for r in csv.DictReader(f)}
    with tempfile.TemporaryDirectory() as td:
        exe=Path(td)/'raw'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-Wall','-Wextra',
                        '-fno-fast-math','-ffp-contract=off',HERE/'hartle.cpp','-o',exe],check=True)
        result=list(compare(args.wheel,exe,rows))
    tables.write_csv(args.output/'cross.csv',result)
    print(len(result),'models, identical joint error decisions')
    for k in ['refinement','tide_rel','parser_rel']+['rel_'+v for v in OBS]:
        peak=max(result,key=lambda r:abs(r[k]))
        print(k,peak['eos'],peak['target'],abs(peak[k]))
        if abs(peak[k])>1.e-6:
            raise ValueError('Check solvers before using these results')


if __name__=='__main__':
    main()
