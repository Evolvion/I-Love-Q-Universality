"""Recompute the complete table comparison from the pinned LALSuite wheel.

The wheel is opened as a data archive. No package is installed or imported.
"""
import argparse
import csv
import gzip
from pathlib import Path
import subprocess as sp
import sys
import tempfile

import summarize
import tables

HERE = Path(__file__).resolve().parent


def rebuild(wheel, dest):
    for name, options in [('tables', []), ('cross', []), ('enclose', []),
                          ('enclose', ['--refined'])]:
        print('Recomputing', name, *options, flush=True)
        sp.run([sys.executable, '-B', HERE/(name+'.py'), wheel, '--output', dest,
                *options], check=True)
    tested = summarize.reconcile(dest)
    with gzip.open(HERE/'results'/'tables.csv.gz', 'rt') as f:
        baseline = {(x['eos'], x['target']): x for x in csv.DictReader(f)}
    assert len(baseline) == len(tested) == 1604
    worst = 0.
    for row in tested:
        old = baseline[row['eos'], row['target']]
        assert (old['screen'], old['passBoth']) == (row['profile'], row['passBoth'])
        for key in ('mass', 'radius', 'Lambda', 'Ibar', 'Qbar'):
            drift = abs(float(row[key])/float(old[key])-1)
            assert drift < 1e-6, (key, drift, row['eos'], row['target'])
            worst = max(worst, drift)
    print(f'PASS. {len(tested)} matched cases. Maximum relative drift {worst:.4g}.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('wheel', type=Path)
    ap.add_argument('--save', type=Path, help='keep new CSV files in a new directory')
    opt = ap.parse_args()
    tables.check_file(opt.wheel, tables.WHEEL)
    if opt.save:
        opt.save.mkdir(parents=True, exist_ok=False)
        rebuild(opt.wheel, opt.save)
    else:
        with tempfile.TemporaryDirectory() as td:
            rebuild(opt.wheel, Path(td))
