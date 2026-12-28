"""Recheck the pressure-width bounds, reference mantles and common core matches."""
from argparse import ArgumentParser
import os
from pathlib import Path
import shlex
import subprocess as sp
import sys
import tempfile

HERE=Path(__file__).resolve().parent
CASES={'SLy22':('SLy','continuous'), 'SLy04':('SLy','continuous')}


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--case',choices=CASES,action='append')
    parser.add_argument('--mesh',choices=('coarse','refined','both'),default='both')
    parser.add_argument('--core-only',action='store_true',help='Omit the separate mantle and endpoint checks')
    opt=parser.parse_args()
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    if not opt.core_only:
        for path in [HERE/'check.py',HERE.parent/'jump_mass.py']:
            sp.run([sys.executable,'-B',path],check=True)
    flags=shlex.split(sp.check_output(['pkg-config','--cflags','--libs','flint'],text=True))
    with tempfile.TemporaryDirectory() as td:
        for tag in opt.case or CASES:
            family,mode=CASES[tag]
            option='MATCH_STATIC_ONLY' if tag=='SLy22' else 'MATCH_BARYONS'
            if tag=='SLy22':
                sp.run([sys.executable,'-B',HERE/'check_sly22.py'],check=True)
            exe=Path(td)/option
            if not exe.exists():
                sp.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-D'+option,
                        '-fno-fast-math','-ffp-contract=off',HERE/'check.cpp','-o',exe,*flags],check=True)
            for mesh,degree in [('coarse','32'),('refined','34')]:
                if opt.mesh not in ('both',mesh):
                    continue
                scale='1e-19' if mesh=='refined' else '1e-18'
                print('Checking',tag,mesh,flush=True)
                with (HERE/(tag+'.txt')).open() as stream:
                    sp.run([exe,family,scale,degree,mesh,mode],stdin=stream,check=True)
    print('All requested layer checks passed.')


if __name__=='__main__':
    main()
