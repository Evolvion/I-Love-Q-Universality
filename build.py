"""Build the unified article or compare it with a clean typesetting pass."""
from __future__ import annotations

import argparse
import hashlib
import os
import re
from pathlib import Path
import shutil
import subprocess as sp
import sys
import tempfile

from pypdf import PdfReader

ROOT = Path(__file__).resolve().parent
PAPER = ROOT / 'paper'
PDF = 'I-Love-Q-Universality.pdf'
DOI = 'https://doi.org/10.5281/zenodo.25658866'


def outline(doc):
    """Read the actual PDF destinations, including nested REVTeX headings."""
    def entries(items):
        for item in items:
            if isinstance(item, list):
                yield from entries(item)
            else:
                index = doc.get_destination_page_number(item)
                if index is None or index < 0:
                    raise ValueError(f'Unresolved bookmark: {item.title}')
                yield item.title, index + 1
    return list(entries(doc.outline))


def appendix_pages(doc):
    sections = [(int(m[1]), p) for title, p in outline(doc)
                if (m := re.match(r'^S(\d+)\. ', title))]
    if [n for n, p in sections] != list(range(1, 12)):
        raise ValueError('Expected the eleven ordered verification bookmarks')
    return dict(sections)


def signature(path: Path):
    doc = PdfReader(path, strict=True)
    if doc.metadata.author != 'Jan Vorel':
        raise ValueError(f'Check authorship of {path.name}')
    sections = appendix_pages(doc)
    entries = outline(doc)
    if entries[-1][0] != 'References' or not 1 < sections[1] <= sections[11] <= entries[-1][1]:
        raise ValueError('Expected the main article, verification sections and references in order')
    # Compare visible content, link targets and embedded image/form streams.
    # Trailer identifiers can change from build to build.
    h = hashlib.sha256(repr(entries).encode())
    targets = doc.named_destinations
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
            if action.get('/S') == '/GoTo':
                dest = targets.get(action['/D'])
                if dest is None or doc.get_destination_page_number(dest) < 0:
                    raise ValueError('Broken internal PDF link')
                h.update(str((doc.get_destination_page_number(dest), dest.left, dest.top)).encode())
            target = str(action.get('/URI', ''))
            h.update(target.encode())
            links.add(target)
    required = {DOI, 'https://github.com/Evolvion/I-Love-Q-Universality',
                'https://zenodo.org/records/25663214'}
    if required - links:
        raise ValueError(f'Missing source links: {required - links}')
    return len(doc.pages), h.digest()


def run():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--check', action='store_true', help='Compare without replacing the PDF.')
    cli.add_argument('--offline', action='store_true', help='Use only cached Tectonic packages.')
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    (PAPER / 'figures').mkdir(exist_ok=True)
    env = dict(os.environ, SOURCE_DATE_EPOCH='1798675200', PYTHONDONTWRITEBYTECODE='1')
    for n in (1, 2):
        sp.run([sys.executable, '-W', 'error', PAPER / 'scripts'/f'figure{n}.py'],
               env=env, check=True, cwd=ROOT)
    (ROOT / 'work').mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=ROOT/'work') as tmp:
        stage = Path(tmp)
        cmd = ['tectonic', '--untrusted', '--keep-logs', '--outdir', tmp]
        if args.offline:
            cmd.append('--only-cached')
        job = sp.run(cmd+['article.tex'], cwd=PAPER, env=env, stdout=sp.PIPE,
                     stderr=sp.STDOUT, text=True)
        if job.returncode:
            raise RuntimeError(job.stdout)
        log = (stage / 'article.log').read_text(errors='replace')
        findings = ('Overfull', 'Missing character:', 'undefined references',
                    'undefined citations', 'There were undefined', 'float stuck',
                    'A float is stuck', 'multiply defined', 'Citation ' + chr(96))
        problems = [s for s in log.splitlines() if any(a in s for a in findings)]
        if problems:
            raise RuntimeError('\n'.join(problems))
        out = stage / 'article.pdf'
        pages, digest = signature(out)
        if args.check:
            if signature(ROOT / PDF) != (pages, digest):
                raise ValueError(f'Current {PDF} differs from rebuild')
        else:
            shutil.copyfile(out, ROOT / PDF)
        print(f'{PDF}   {pages} pages   content {digest.hex()[:16]}')


if __name__ == '__main__':
    run()
