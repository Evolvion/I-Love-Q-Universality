"""Recompute the aggregate table and every missed target without the upstream archive."""
import csv
import gzip
from pathlib import Path
import subprocess as sp
import sys
import tempfile

HERE=Path(__file__).resolve().parent
RESULTS=HERE/'results'


def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    with tempfile.TemporaryDirectory() as td:
        temp=Path(td)
        for stem in ('tables','cross','certificates','refined'):
            name=stem+'.csv'
            (temp/name).write_bytes(gzip.decompress((RESULTS/(name+'.gz')).read_bytes()))
        sp.run([sys.executable,'-B',HERE/'summarize.py',temp,'--record',temp/'computed'],check=True)
        for name in ('coverage.csv','misses.csv'):
            with (temp/'computed'/name).open(newline='') as a, (RESULTS/name).open(newline='') as b:
                if list(csv.reader(a))!=list(csv.reader(b)):
                    raise ValueError(f'Archived rows differ for {name}')
        print('Reproduced both summary tables from the four archived row sets.')


if __name__=='__main__':
    main()
