"""Replay the frozen selection. Only columns 1, 2, 3 and 5 enter the prediction."""
import argparse
import hashlib
import json
import math
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
DIGESTS = {
    'qlimr_input.zip': '969283cb21758729f5ca5cf290fcd487d9a1582a8f7c3a8ed303d23ceebba3f0',
    'qlimr_output.zip': '9c18bd65ba3546d8468fbea15ff8fd819a5271e97f7f1e1b6ebde79f06061170',
    'qlimr-v1.0.0.zip': '9b254487903f59d67c8a24a95902b591711554bf2c57c08a00296bfe7139f599',
}
PLAN = 'b51b3d1c5e2508d6ba5f60919cba7bc043d7e765871dfc9ef0ab05347b37570e'
THEOREM = '10a625e76b6646ca493c828ea91b3910e12d5b98a3168d05e98c2f732ed92372'


def ensure(test, reason):
    if not test:
        raise ValueError(reason)


def digest(path):
    with open(path, 'rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def predict(tide):
    s = (math.log(tide) - 5.5) / 4
    inertia = math.exp(2.39094 + s * (0.98826 + s * (0.20513 - 0.02903*s)))
    quad = math.exp(1.55483 + s * (1.26403 + s * (-0.01657 + s * (-0.10051 + 0.04952*s))))
    return round(inertia, 10), round(quad, 10)


def ids(z, root, filename):
    for name in z.namelist():
        parts = name.split('/')
        if (len(parts) == 3 and parts[0] == root and parts[2] == filename
                and parts[1] and not parts[1].startswith('.')):
            yield parts[1]


def protocol():
    """Keep the original plan and theorem byte-for-byte, including their old links.
    Check that the active statement through the last hypothesis and error bound
    has stayed identical when the accompanying proof notes were reorganized.
    """
    frozen = HERE / 'frozen_theorem.txt'
    current = HERE.parents[1] / 'theory/mechanism/UNIFIED.md'
    ensure(digest(HERE / 'PLAN.md') == PLAN, 'selection plan changed')
    ensure(digest(frozen) == THEOREM, 'archived theorem changed')
    marker = b'\n## Why the same condition controls both observables\n'
    before, found, _ = frozen.read_bytes().partition(marker)
    now, still, _ = current.read_bytes().partition(marker)
    ensure(found and still and now == before, 'active theorem differs from the frozen rule')


def select(archives):
    protocol()
    for f in ('qlimr_input.zip', 'qlimr_output.zip'):
        ensure(digest(archives / f) == DIGESTS[f], 'archive changed ' + f)
    with ZipFile(archives / 'qlimr_input.zip') as inp, ZipFile(archives / 'qlimr_output.zip') as out:
        names = sorted(set(ids(inp, 'qlimr_input', 'eos_validated.csv'))
                       & set(ids(out, 'qlimr_output', 'observables.csv')))
        name = names[0]
        output = f'qlimr_output/{name}/observables.csv'
        records = []
        lines = out.read(output).splitlines(keepends=True)
        for rownum, line in enumerate(lines, start=1):
            if line.strip():
                fields = line.split(b',')
                e, r, m, tide = [float(fields[i]) for i in (0, 1, 2, 4)]
                ensure(all(math.isfinite(x) and x > 0 for x in (e, r, m)), 'bad sequence')
                records.append((e, r, m, tide, rownum))
        records.sort(key=lambda t: t[0])
        last = next((i for i in range(len(records)-1) if records[i][2] > records[i+1][2]),
                    len(records)-1)
        e, r, m, tide, row = min(records[:last+1], key=lambda t: abs(t[2]-1.4))
        ensure(tide > 0 and math.isfinite(tide), 'missing tide')
        i, q = predict(tide)
        pred = dict(sequence=name, n_sequences=len(names), source=output,
                    row_one_based=row, n_rows=len(records), last_considered_row=records[last][4],
                    eps_MeV_fm3=e, R_km=r, M_solar=m, Lambda=tide, I_prediction=i, Q_prediction=q)
        files = {f: inp.read(f'qlimr_input/{name}/{f}')
                 for f in ('eos_validated.csv', 'config_validated.yaml')}
        files['prediction.json'] = (json.dumps(pred, indent=2) + '\n').encode()
        files['published.csv'] = lines[row-1]
        return files


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('archives', type=Path)
    ap.add_argument('--extract', type=Path, help='write excerpts to an empty directory')
    args = ap.parse_args()
    extracted = select(args.archives)
    if args.extract:
        args.extract.mkdir(parents=True, exist_ok=True)
        for f, data in extracted.items():
            with (args.extract / f).open('xb') as stream:
                stream.write(data)
    else:
        for f, data in extracted.items():
            ensure((HERE / f).read_bytes() == data, 'mismatch in ' + f)
    print(extracted['prediction.json'].decode().strip())
