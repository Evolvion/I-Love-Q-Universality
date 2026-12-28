"""Build unmodified QLIMR v1.0.0 in a disposable directory and evaluate the frozen row."""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import subprocess as sp
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from selection import DIGESTS, HERE, digest, ensure

PREDICTION = 'bde7f9f228141de9d0098569e51e5ef174a5762e77a28dbde3be460a1807f10c'


def compile_code(archive, src, gsl, yaml):
    ensure(digest(archive) == DIGESTS['qlimr-v1.0.0.zip'], 'wrong code archive')
    with ZipFile(archive) as z:
        for entry in z.namelist():
            name = Path(entry)
            if name.parent == Path('qlimr-v1.0.0/src') and name.suffix in ('.cpp', '.hpp'):
                (src / name.name).write_bytes(z.read(entry))
    files = sorted(src.glob('*.cpp'))
    ensure(len(files) == 8, 'incomplete QLIMR source')
    inc = [f'-I{p}/include' for p in (gsl, yaml) if p]
    lib = ([str(gsl / 'lib' / f'lib{n}.a') for n in ('gsl', 'gslcblas')]
           if gsl else ['-lgsl', '-lgslcblas'])
    if yaml:
        lib.append(f'-L{yaml}/lib')
    sp.run([os.environ.get('CXX', 'c++'), '-std=gnu++17', '-O3', '-I.', *inc,
            *files, *lib, '-lyaml-cpp', '-lm', '-o', 'qlimr'], cwd=src, check=True)


def evaluate(src, density, rotation, r0='0.0004', wb='0.1', a22='1.0'):
    config = (HERE / 'config_validated.yaml').read_text()
    edits = {'eps_sequence': ('true', 'false'), 'single_epsilon': ('700.0', str(density)),
             'R_start': ('0.0004', r0), 'wb11_c': ('0.1', wb), 'A22_int': ('1.0', a22)}
    if rotation:
        edits.update(compute_inertia=('false', 'true'), compute_quadrupole=('false', 'true'))
    for key, (old, new) in edits.items():
        field = f'  {key}: {old}\n'
        ensure(config.count(field) == 1, 'configuration mismatch ' + key)
        config = config.replace(field, f'  {key}: {new}\n')
    (src.parent / 'input/config_validated.yaml').write_text(config)
    result = src.parent / 'output/observables.csv'
    if result.exists():
        result.unlink()  # only the previous result within this private temporary directory
    sp.run([src / 'qlimr'], cwd=src, stdout=sp.DEVNULL, check=True)
    data = result.read_text().strip().splitlines()
    ensure(len(data) == 1, 'expected one output')
    e, r, m, i, tide, q, *_ = map(float, data[0].split(','))
    ensure(abs(e/density - 1) < 1e-9, 'wrong central density')
    row = dict(eps_MeV_fm3=e, R_km=r, M_solar=m, Lambda=tide)
    if rotation:
        row.update(Ibar=i, Qbar=q)
    ensure(all(math.isfinite(x) and x > 0 for x in row.values()), 'invalid outputs')
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('archive', type=Path)
    ap.add_argument('--gsl', type=Path, help='optional GSL prefix with static libgsl and libgslcblas')
    ap.add_argument('--yaml', type=Path, help='optional yaml-cpp prefix')
    ap.add_argument('--save', type=Path, help='write output to a new file')
    args = ap.parse_args()
    ensure(digest(HERE / 'prediction.json') == PREDICTION, 'prediction changed')
    pred = json.loads((HERE / 'prediction.json').read_text())
    e = pred['eps_MeV_fm3']
    with TemporaryDirectory() as td:
        tmp = Path(td)
        for folder in ('src', 'input', 'output'):
            (tmp / folder).mkdir()
        src = tmp / 'src'
        shutil.copyfile(HERE / 'eos_validated.csv', tmp / 'input/eos_validated.csv')
        compile_code(args.archive, src, args.gsl.resolve() if args.gsl else None,
                     args.yaml.resolve() if args.yaml else None)
        rows = dict(static=evaluate(src, e, False), rotation=evaluate(src, e, True),
                    half_start=evaluate(src, e, True, r0='0.0002'),
                    other_seeds=evaluate(src, e, True, wb='0.2', a22='0.5'))
    for key, row in rows.items():
        print(key, row)
        print('relative differences from release',
              {k: row[k]/pred[k]-1 for k in ('R_km', 'M_solar', 'Lambda')})
        if 'Ibar' in row:
            print('signed errors (%)',
                  {k: 100*(pred[k+'_prediction']/row[k+'bar']-1) for k in ('I', 'Q')})
    if args.save:
        with args.save.open('x') as out:
            json.dump(rows, out, indent=2, allow_nan=False)
            out.write('\n')
    else:
        saved = json.loads((HERE / 'rotation.json').read_text())
        for test, values in rows.items():
            for key, x in values.items():
                ensure(abs(x / saved[test][key] - 1) < 1e-5, f'drift in {test} {key}')


if __name__ == '__main__':
    main()
