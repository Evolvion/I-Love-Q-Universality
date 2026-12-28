"""Replay the numerical and algebraic inputs to the two theorems.

Use Python 3.10+ without -O. Binaries live in a temporary directory.
Subcommands select independent checks. No network or data downloads.
"""
from argparse import ArgumentParser
import gzip
import hashlib
import os
from pathlib import Path
import shlex
import subprocess as sp
import sys
import tempfile

HERE = Path(__file__).resolve().parent
PROFILE = HERE / 'profile'
CXX = os.environ.get('CXX', 'c++')
FLAGS = ['-O3', '-std=c++17', '-Wall', '-Wextra', '-fno-fast-math',
         '-ffp-contract=off', '-I'+str(HERE.parent/'include'),
         '-I'+str(PROFILE), '-I'+str(HERE)]
SHA = 'e213c77b89438af263ee1e62b966354934240ed5e90a50d3d7a205eac290cf95'


def run(args, data=None):
    print('+', ' '.join(map(str, args)), flush=True)
    sp.run(args, input=data, check=True)


def python(stem, *params):
    run([sys.executable, '-B', HERE/(stem+'.py'), *params])


def cpp(stem, *defines, data=None, libraries=(), params=()):
    flags = []
    for lib in libraries:
        flags.extend(shlex.split(sp.check_output(
            ['pkg-config', '--cflags', '--libs', lib], text=True)))
    with tempfile.TemporaryDirectory() as td:
        exe = Path(td)/'test'
        run([CXX, *FLAGS, *defines, HERE/(stem+'.cpp'), '-o', exe, *flags])
        run([exe, *params], data)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--section', required=True, choices=[
        'forward', 'surface', 'integer', 'rank', 'symbolic', 'limits', 'models',
        'mantles', 'layers', 'baryons', 'material'])
    parser.add_argument('--refined', action='store_true',
                        help='Repeat the bounds for pairs and layers at a second order.')
    parser.add_argument('--proposal', type=Path,
                        help='An alternative uncompressed witness for the forward test.')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    task = args.section
    if args.proposal and task not in ('forward','surface','integer'):
        parser.error('Only the forward and arithmetic checks accept a proposal.')
    if task in ('forward','surface','integer'):
        if args.proposal:
            data = args.proposal.read_bytes()
        else:
            data = gzip.decompress((PROFILE/'one_sided.txt.gz').read_bytes())
            if hashlib.sha256(data).hexdigest() != SHA:
                raise ValueError('The uncompressed polynomial witness has changed.')
        if task == 'forward':
            cpp('profile/verify', '-DONE_SIDED', data=data)
        if task == 'surface':
            cpp('arb_surface', data=data, libraries=['flint'])
        if task == 'integer':
            cpp('integer_profile', data=data, libraries=['gmpxx'])
    elif task == 'rank':
        for name in ('rank','rank_direct','rank_lean'):
            python('../'+name)
    elif task == 'symbolic':
        python('../rank_pressure')
        python('identities')
    elif task == 'material':
        python('material_rule')
        python('material_independent')
    elif task == 'limits':
        cpp('matched_width', params=['16'])
        if args.refined:
            cpp('matched_width', params=['12'])
    elif task == 'models':
        cpp('profile/models')
        python('../../validation/validate_poly')
    elif task == 'mantles':
        python('jump_mass')
    elif task == 'layers':
        python('layers/verify', '--mesh', 'both' if args.refined else 'coarse')
    elif task == 'baryons':
        python('jump_mass')
        for eos in ('SLy','H4'):
            data = (HERE/'transition'/(eos+'_baryons.txt')).read_bytes()
            cpp('transition/check','-DMATCH_BARYONS',data=data,
                libraries=['flint'],params=[eos])
            if args.refined:
                cpp('transition/check','-DMATCH_BARYONS',data=data,
                    libraries=['flint'],params=[eos,'1e-18','34','refined'])
    print('PASS', task)


if __name__ == '__main__':
    main()
