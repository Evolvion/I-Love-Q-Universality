"""Fast consistency tests for the draft, with no external data or network access."""
from collections import Counter
import csv
from fractions import Fraction
import gzip
import hashlib
from html.parser import HTMLParser
import math
from pathlib import Path
import re
import sys
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
PREPRINT = 'https://zenodo.org/records/25663214'
sys.path.insert(0, str(ROOT))
from build import DOCS, DOI, signature
from validation.public_case.selection import protocol
from theory.mechanism.verify_unified import SHA


def inputs():
    protocol()
    path = ROOT/'theory/mechanism/profile/one_sided.txt.gz'
    assert hashlib.sha256(gzip.decompress(path.read_bytes())).hexdigest() == SHA
    for name, pages in DOCS.values():
        signature(ROOT/name, pages)
    source = (ROOT/'paper/appendix.tex').read_text()
    assert re.findall(r'\\partpage\{(\d+)\}', source) == [str(i) for i in range(1, 12)]
    assert DOI in (ROOT/'paper/references.bib').read_text()
    assert DOI in (ROOT/'README.md').read_text()
    assert DOI not in (ROOT/'CITATION.cff').read_text(), 'A companion DOI cannot identify this paper'
    print('PASS. Frozen rule, witness, two PDFs, appendix sections and companion citation.')


class Page(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids = set()
        self.refs = []
        self.preprint_link = False

    def handle_starttag(self, tag, attrs):
        for key, value in attrs:
            if key == 'id':
                assert value not in self.ids, f'Duplicate HTML id {value}'
                self.ids.add(value)
            if tag == 'a' and key == 'href' and value == PREPRINT:
                self.preprint_link = True
            elif key in ('href','src'):
                if tag != 'a':
                    assert not urlsplit(value).scheme and not value.startswith('//'), 'Remote asset in offline reader'
                self.refs.append(value)


def links():
    front = ROOT/'index.html'
    documents = {}
    refs = []
    for path in (front, ROOT/'letter.html', ROOT/'appendix.html'):
        doc = Page()
        doc.feed(path.read_text())
        doc.close()
        documents[path] = doc
        refs.extend((path, url) for url in doc.refs)
    page = documents[front]
    assert page.preprint_link, 'Missing Zenodo preprint link in the guide'
    assert f']({PREPRINT})' in (ROOT/'README.md').read_text()
    assert PREPRINT in (ROOT/'CITATION.cff').read_text()
    script = (ROOT/'guide/app.js').read_text()
    for key in re.findall(r"\$\('([\w-]+)'\)", script):
        assert key in page.ids, key
    for n in range(1, 12):
        assert f's{n}' in documents[ROOT/'appendix.html'].ids
        assert f'eq-{n}' in documents[ROOT/'letter.html'].ids
    for folder in ('lean','theory','validation'):
        docs = ((ROOT/folder).rglob('*.md') if folder != 'lean' else [ROOT/'lean/README.md'])
        for doc in docs:
            refs.extend((doc, v) for v in re.findall(r'\]\(([^)\s]+)\)', doc.read_text()))
    for doc in (ROOT/'README.md', ROOT/'REPRODUCE.md'):
        refs.extend((doc, v) for v in re.findall(r'\]\(([^)\s]+)\)', doc.read_text()))
    count = 0
    for src, url in refs:
        ref = urlsplit(url)
        if ref.scheme in ('http','https','mailto'):
            continue
        path = (src.parent/unquote(ref.path)).resolve() if ref.path else src
        assert path.is_relative_to(ROOT) and path.exists(), (src, url)
        if ref.fragment and path in documents:
            # Hash subroutes are also checked against the JS index in guide/review-test.js.
            target = ref.fragment.split('/', 1)[0] if path == front else ref.fragment
            assert target in documents[path].ids, (src, url)
        if path.suffix == '.pdf' and ref.fragment:
            pages = dict(DOCS.values())[path.name]
            assert ref.fragment in {f'page={i}' for i in range(1,pages+1)}, url
        count += 1
    print(f'PASS. {count} local references across the site and repository, including S1–S11.')


def arithmetic():
    # Strictly outward-rounded corners of both quadrupole intervals in S6.
    for a, b, floor in [('4.0757273','4.1666705','0.01103'),
                        ('4.3510354','4.4395672','0.01007')]:
        lo, hi = Fraction(a), Fraction(b)
        assert (hi-lo)/(hi+lo) > Fraction(floor)
    for bound, target in [(.00548,.0055),(.00985,.0099)]:
        assert math.expm1(bound) < target
    print('PASS. S4 logarithmic margins and S6 minimax arithmetic for R and J.')


def targets(row, fields):
    tide = float(row['Lambda'])
    i,q = (float(row[f]) for f in fields)
    assert all(x>0 and math.isfinite(x) for x in (tide,i,q))
    s = (math.log(tide)-5.5)/4
    pi = math.exp(2.39094+.98826*s+.20513*s*s-.02903*s**3)
    pq = math.exp(1.55483+1.26403*s-.01657*s*s-.10051*s**3+.04952*s**4)
    return abs(pi/i-1)<.0055, abs(pq/q-1)<.0099


def models():
    data = ROOT/'validation'
    groups = Counter()
    laws = set()
    with gzip.open(data/'results/tables.csv.gz','rt') as f:
        for r in csv.DictReader(f):
            passed = targets(r, ('Ibar','Qbar'))
            assert passed == tuple(r['pass'+k]=='1' for k in ('I','Q'))
            laws.add(r['eos'])
            groups[r['group'], r['screen'], all(passed)] += 1
    assert len(laws) == 146
    expected = Counter()
    for group,total,inside,miss in [('fixed',802,554,15),('between',656,498,6),('endpoint',146,0,58)]:
        expected[group,'inside',True] = inside
        expected[group,'outside',True] = total-inside-miss
        expected[group,'outside',False] = miss
    assert groups == expected, groups
    stress = Counter()
    with gzip.open(data/'stress/cases.csv.gz','rt') as f:
        for k,r in enumerate(csv.DictReader(f), 1):
            assert k == int(r['id'])
            passes = targets(r, ('I','Q'))
            assert passes == tuple(r['test'+k]=='pass' for k in ('I','Q'))
            stress[r['status'], all(passes)] += 1
    assert stress == {('inside',True):1942, ('excluded',False):4562, ('excluded',True):7374}
    with (data/'sequence/sequence.csv').open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows)==len({(r['law'],r['M_solar']) for r in rows})==68
    middle, = [r for r in rows if r['law']=='SLy22' and float(r['M_solar'])==1.675]
    assert round(float(middle['dR_m']),2)==-1.86
    assert round(float(middle['Lambda2_ppm'])*1e-4,3)==-.167
    print('PASS. Recomputed target decisions for 1,604 tabulated and 13,878 synthetic stars.')
    print('PASS. Checked the 68-row fixed-law sequence and the third-mass example.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    inputs()
    links()
    arithmetic()
    models()
