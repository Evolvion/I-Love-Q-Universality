"""Compare external outputs and solve the same tabulation with a specified different interpolant."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import subprocess as sp
import sys
import tempfile

from selection import HERE, digest, ensure, predict

sys.path.insert(0, str(HERE.parent))
import tables
import enclose


def signed(pred, ref):
    return [100*(pred[k+'_prediction']/ref[k+'bar']-1) for k in ('I', 'Q')]


def external():
    from qlimr import PREDICTION
    ensure(digest(HERE / 'prediction.json') == PREDICTION, 'different prediction')
    pred = json.loads((HERE / 'prediction.json').read_text())
    e, r, m, i, tide, q, *_ = map(float, (HERE / 'published.csv').read_text().split(','))
    ensure(math.isnan(i) and math.isnan(q), 'check original row')
    ensure([e, r, m, tide] == [pred[k] for k in ('eps_MeV_fm3', 'R_km', 'M_solar', 'Lambda')],
           'different published inputs')
    ensure(predict(tide) == (pred['I_prediction'], pred['Q_prediction']), 'different formula')
    rows = json.loads((HERE / 'rotation.json').read_text())
    ensure(set(rows) == {'static', 'rotation', 'half_start', 'other_seeds'}, 'missing run')
    for test, ref in rows.items():
        ensure(all(abs(ref[k]/pred[k]-1) < 3e-6 for k in ('M_solar', 'R_km', 'Lambda')),
               'external static results drifted')
        if test != 'static':
            di, dq = signed(pred, ref)
            print(f'{test}  I={ref["Ibar"]:.9f}  Q={ref["Qbar"]:.9f}  errors {di:+.6f}% {dq:+.6f}%')
            ensure(abs(di) < 0.55 and abs(dq) < 0.99, 'frozen test failed')
    return pred


def point(raw, target, per):
    pts = list(tables.interpolate(raw, per))
    ensure(all(p1 > p0 and e1 > e0 for (p0,e0),(p1,e1) in zip(pts, pts[1:])),
           'nonmonotone EOS')
    pc = next(p0+(p1-p0)*(target-e0)/(e1-e0)
              for (p0,e0),(p1,e1) in zip(pts, pts[1:]) if e0 <= target <= e1)
    return pts, pc


def independent(exe, pts, pc):
    body = f'{len(pts)} 1\n' + ''.join(f'{p!r} {e!r}\n' for p,e in pts) + f'{pc!r}\n'
    s, *numbers = sp.check_output([exe, '4'], input=body, text=True).split()
    ensure(s == 'ok', s)
    return dict(zip(('mass','radius','Lambda','Ibar','Qbar','lambda_y','n'),
                    map(float, numbers), strict=True))


def solve(pred):
    raw = []
    # MeV fm^-3 -> 10^15 g cm^-3 c^2
    unit = 1.602176634e33 / (2.99792458e10**2 * 1e15)
    with (HERE / 'eos_validated.csv').open() as stream:
        for e,p in csv.reader(stream):
            raw.append((float(p)*unit, float(e)*unit))
    target = pred['eps_MeV_fm3']*unit
    ans = []
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        for name in ('projected', 'hartle', 'enclose'):
            sp.run([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                    '-fno-fast-math', '-ffp-contract=off', '-DREFINE',
                    HERE.parent / (name+'.cpp'), '-o', tmp/name], check=True)
        for per in (40, 160):
            pts, pc = point(raw, target, per)
            stars = [('external', 'one', pc)]
            a = tables.batch(tmp/'projected', raw, stars, per)[pc, 4]
            ensure(a['status'] == 'ok', 'projected solve failed')
            b = independent(tmp/'hartle', pts, pc)
            keys = ('mass', 'radius', 'Lambda', 'Ibar', 'Qbar')
            diff = max(abs(a[k]/b[k]-1) for k in keys)
            cert, = enclose.check(tmp/'enclose', pred['sequence'], pts, stars, 16, 2)
            result = dict(per_decade=per, pc=pc, knots=len(pts),
                          profile=cert['profile'], cause=cert['cause'],
                          projected={k:a[k] for k in keys}, unprojected={k:b[k] for k in keys},
                          max_relative_difference=diff, self_prediction_pct=[100*a['eI'],100*a['eQ']],
                          release_prediction_pct=signed(pred, b))
            print(json.dumps(result, indent=2))
            ensure(diff < 2e-6, 'solvers disagree')
            ans.append(result)
    return ans


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--solve', action='store_true', help='rebuild two response solvers and enclose profiles')
    ap.add_argument('--save', type=Path, help='record a new result on --solve')
    args = ap.parse_args()
    pred = external()
    if args.solve:
        results = solve(pred)
        if args.save:
            with args.save.open('x') as out:
                json.dump(results, out, indent=2, allow_nan=False)
                out.write('\n')
        else:
            saved = json.loads((HERE/'internal.json').read_text())
            for a,b in zip(results,saved,strict=True):
                ensure(a['profile'] == b['profile'], 'class changed')
                for k,v in a['projected'].items():
                    ensure(abs(v/b['projected'][k]-1) < 1e-6, f'change in {k}')


if __name__ == '__main__':
    main()
