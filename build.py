"""Build the two review PDFs, or compare them to a clean typesetting pass."""
from __future__ import annotations

import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess as sp
import sys
import tempfile

from pypdf import PdfReader

ROOT = Path(__file__).resolve().parent
PAPER = ROOT / 'paper'
DOCS = {'article': ('I-Love-Q-Universality.pdf', 5), 'appendix': ('Verification.pdf', 11)}
DOI = 'https://doi.org/10.5281/zenodo.25658866'


def signature(path: Path, pages: int):
    doc = PdfReader(path, strict=True)
    if len(doc.pages) != pages or doc.metadata.author != 'Jan Vorel':
        raise ValueError(f'Check pages and authorship of {path.name}')
    # Compare visible content, link targets and embedded image/form streams.
    # Trailer identifiers can change from build to build.
    h = hashlib.sha256()
    links = set()
    for page in doc.pages:
        content = page.get_contents().get_data()
        if len(content) < 800:
            raise ValueError('Unexpected blank or short page')
        h.update(content)
        for obj in page['/Resources'].get('/XObject', {}).get_object().values() if '/XObject' in page['/Resources'] else ():
            h.update(obj.get_object().get_data())
        for a in page.get('/Annots', []):
            action = a.get_object().get('/A', {})
            target = str(action.get('/URI', ''))
            h.update(target.encode())
            links.add(target)
    if pages == DOCS['article'][1] and DOI not in links:
        raise ValueError('Missing version-specific DOI link to the companion preprint')
    return h.digest()


def run():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--check', action='store_true', help='Compare without replacing either PDF.')
    cli.add_argument('--offline', action='store_true', help='Use only cached Tectonic packages.')
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    (PAPER / 'figures').mkdir(exist_ok=True)
    env = dict(os.environ, SOURCE_DATE_EPOCH='1798243200', PYTHONDONTWRITEBYTECODE='1')
    for n in (1, 2):
        sp.run([sys.executable, '-W', 'error', PAPER / 'scripts'/f'figure{n}.py'],
               env=env, check=True, cwd=ROOT)
    (ROOT / 'work').mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=ROOT/'work') as tmp:
        stage = Path(tmp)
        for source, (name, pages) in DOCS.items():
            cmd = ['tectonic', '--untrusted', '--keep-logs', '--outdir', tmp]
            if args.offline:
                cmd.append('--only-cached')
            job = sp.run(cmd+[source+'.tex'], cwd=PAPER, env=env, stdout=sp.PIPE,
                         stderr=sp.STDOUT, text=True)
            if job.returncode:
                raise RuntimeError(job.stdout)
            log = (stage/(source+'.log')).read_text(errors='replace')
            findings = ('Overfull', 'Missing character:', 'undefined references',
                        'undefined citations', 'There were undefined', 'float stuck',
                        'A float is stuck', 'multiply defined', 'Citation ' + chr(96))
            problems = [s for s in log.splitlines() if any(a in s for a in findings)]
            if problems:
                raise RuntimeError('\n'.join(problems))
            out = stage/(source+'.pdf')
            digest = signature(out, pages)
            if args.check and signature(ROOT/name, pages) != digest:
                raise ValueError(f'Current {name} differs from rebuild')
            print(f'{name}   {pages} pages   content {digest.hex()[:16]}')
        if not args.check:
            for src, (name, _) in DOCS.items():
                shutil.copyfile(stage/(src+'.pdf'), ROOT/name)


if __name__ == '__main__':
    run()
