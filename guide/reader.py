"""Generate the two offline HTML reading views from the published TeX.

Run from the repository root with Python 3.12 and Pandoc 3.11. The checked-in
pages include native MathML. Readers need no external typesetter or server.
"""
from argparse import ArgumentParser
from hashlib import sha256
from html import escape
import io
import json
from pathlib import Path
import re
import subprocess as sp
import sys

from pypdf import PdfReader

from annotations import APPENDIX, ARTICLE

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from build import PDF, appendix_pages

PAPER = ROOT / "paper"
TEX = (PAPER / "article.tex").read_text(encoding="utf-8")
SUPP = (PAPER / "appendix.tex").read_text(encoding="utf-8")
BIB = (PAPER / "references.bib").read_text(encoding="utf-8")
META = dict(re.findall(r"\\(title|author|date|email)\{([^{}]+)\}", TEX))
TITLE = META["title"].replace("--", "–")
ALT = {
    "fig1": "The two high-quadrupole profiles enter the shaded low-density region. At the same tide their paired predictions separate vertically. All filled blue points fall inside the error band.",
    "fig2": "A discontinuity and a continuous layer give the same five observables at the two endpoint masses. Differences in radius and tidal response appear between the endpoints.",
}
# Only the beginning page is used for a passage that spans two pages.
BREAKS = ("radial-rate", "theorem-1", "limits", "rank", "discussion")
FLOAT_PAGES = {"table-3": 6}
PRIMARY = ["eq-2", "eq-4", "eq-7", "eq-9", "fig-1", "eq-10", "rank", "theorem-2",
           "baryons", "layers", "verification"]
ROMAN = ("I", "II", "III", "IV", "V", "VI", "VII")
DISPLAY = r"\\begin\{(equation|align\*?)\}.*?\\end\{\1\}|\\\[.*?\\\]"
MARK = "ZZZENDUNITZZZ"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def pandoc(content, source, target, *options):
    r = sp.run(["pandoc", "-f", source, "-t", target, "--wrap=none", *options],
               input=content, capture_output=True, text=True, encoding="utf-8", check=True)
    require(not r.stderr.strip(), r.stderr)
    return r.stdout


def paper_parts():
    body = TEX.split(r"\maketitle")[1].split(r"\input{appendix}")[0]
    body = re.sub(r"\\begin\{(equation|align|figure|table\*?)\}.*?\\end\{\1\}",
                  lambda m: "\n\n"+m[0]+"\n\n", body, flags=re.S)
    blocks = [TEX.split(r"\begin{abstract}")[1].split(r"\end{abstract}")[0].strip()]
    blocks += [s.strip() for s in re.split(r"\n\s*\n", body.strip()) if s.strip()]
    start = ntext = neq = sec = 0
    page = 1
    heading = "Abstract"
    for src in blocks:
        if src.startswith(r"\section"):
            heading = ROMAN[sec] + ". " + re.fullmatch(r"\\section\{([^}]+)\}\\label\{sec:\w+\}", src)[1]
            sec += 1
            continue
        pos = TEX.index(src, start)
        start = pos + len(src)
        line = TEX.count("\n", 0, pos)+1
        uid, appendix, lean, title, note = ARTICLE[line]
        label = "Abstract"
        if uid.startswith("eq-"):
            neq += 1
            require(uid == f"eq-{neq}" and src.startswith(r"\begin"), "Equation order changed")
            label = f"Eq. ({neq})"
        elif uid.startswith("fig-"):
            label = "Figure "+uid[-1]
        elif uid.startswith("table-"):
            label = "Table "+ROMAN[int(uid[-1])-1]
        elif uid != "abstract":
            ntext += 1
            label = f"Passage {ntext}"
        if uid in BREAKS:
            page += 1
        yield dict(id=uid, label=label, page=FLOAT_PAGES.get(uid, page), title=title,
                   note=note, appendix=appendix, lean=lean, src=src, heading=heading,
                   lines=[line, line+src.count("\n")])
        heading = ""
    require(neq == 11 and sec == 7, "Review the paper’s numbering")


def appendix_parts():
    pages = appendix_pages(PdfReader(ROOT / PDF))
    sections = re.split(r"(?=^\\partpage\{)", SUPP.split(r"\finishverification")[0], flags=re.M)[1:]
    require(len(sections) == 11, "Unexpected appendix length")
    for n, section in enumerate(sections, 1):
        m = re.match(r"\\partpage\{(\d+)\}\{([^}]+)\}", section)
        require(int(m[1]) == n, "Section numbering changed")
        heading = "S%d. %s" % (n, m[2])
        pieces = re.split(r"(?=^\\sub\{)", section, flags=re.M)
        if pieces[0].strip() == m[0]:
            pieces.pop(0)
        for k, piece in enumerate(pieces):
            src = piece.strip().removesuffix(r"\clearpage").rstrip()
            line = SUPP.count("\n", 0, SUPP.index(src))+1
            lean, note = APPENDIX[line]
            sub = re.match(r"\\sub\{([^}]+)\}", src)
            uid = f"s{n}" + (f"-{k+1}" if k else "")
            page = pages[n] + section[:section.index(src)].count(r"\clearpage")
            yield dict(id=uid, label=f"S{n}" + (f" · {k+1}" if k else ""), page=page,
                       title=sub[1] if sub else m[2], note=note, lean=lean, appendix=n,
                       heading="" if k else heading, src=src, lines=[line, line+src.count("\n")],
                       paper=PRIMARY[n-1])


def bibliography(cited):
    records = {r["id"]: r for r in json.loads(pandoc(BIB, "biblatex", "csljson"))}
    err = records.pop("Hinderer2009erratum")
    require(len(cited) == 29 and set(records) == set(cited) and "Hinderer2008" in cited,
            "Review the bibliography or the linked erratum")
    links = {"Kamata2026": "https://arxiv.org/abs/"+re.search(r"eprint=\{([^}]+)\}", BIB)[1],
             "LALSuite": re.search(r"\\href\{(https://pypi.org/[^}]+)\}", BIB)[1]}
    rows = []
    for i, key in enumerate(cited, 1):
        rec = records[key]
        authors = [a.get("literal") or " ".join(x for x in (
            a.get("given"), a.get("dropping-particle"), a.get("family")) if x) for a in rec["author"]]
        year = rec["issued"]["date-parts"][0][0]
        journal = " ".join(filter(None, (rec.get("container-title") or rec.get("publisher"),
                            rec.get("volume"), rec.get("page", "").replace("-", "–"))))
        url = "https://doi.org/"+rec["DOI"] if "DOI" in rec else links[key]
        link = f'<a href="{escape(url)}" rel="noopener noreferrer" target="_blank">{escape(rec["title"])}</a>'
        correction = ""
        if key == "Hinderer2008":
            correction = (f' <a href="https://doi.org/{escape(err["DOI"])}" rel="noopener noreferrer" '
                          'target="_blank">Erratum, Astrophys. J. 697, 964 (2009)</a>')
        rows.append(f'<li id="ref-{i}">{escape(", ".join(authors))} ({year}). {link}'
                    + (f'. {escape(journal)}' if journal else "") + correction + "</li>")
    return ('<section class="reference-list" id="references" aria-labelledby="references-title">'
            '<h2 id="references-title">References</h2><ol>\n'+"\n".join(rows)+"</ol></section>")


def path_link(m):
    name = m[1]
    label = "<code>"+escape(name)+"</code>"
    if name.startswith(("Universality.", "Flow.")):
        target = name.removeprefix("Universality.")
        if target in ("signed", "equal_tide"):
            target = "Universality."+target
        url = "index.html#review/"+target
    elif name == "lean/":
        url = "index.html#review/reproduce"
    elif name == "SLy04.txt":
        url = "theory/mechanism/layers/SLy04.txt"
    elif "/" in name or name.endswith(".md"):
        require((ROOT/name).is_file(), "Missing file "+name)
        url = name
    else:
        return label
    return f'<a href="{escape(url)}">{label}</a>'


class Renderer:
    """Let Pandoc interpret text and math. Handle the two journals' layout commands here."""
    def __init__(self, rows, supplement):
        self.supplement = supplement
        self.cited, self.parts, self.inlines = [], [], []
        self.equations = 0
        self.targets = {tag: r["id"] for r in rows for tag in re.findall(r"\\label\{([^}]+)\}", r["src"])}

    def protect(self, html):
        self.inlines.append(html)
        return "ZZZLINK%dZZZ" % (len(self.inlines)-1)

    def cite(self, m):
        items = []
        for key in m[1].split(","):
            if key == "*Hinderer2009erratum":
                require(self.cited[-1] == "Hinderer2008", "Erratum grouping")
                continue
            if key not in self.cited:
                self.cited.append(key)
            i = self.cited.index(key)+1
            items.append(f'<a href="#ref-{i}" aria-label="Reference {i}">{i}</a>')
        return self.protect('<span class="cite">['+", ".join(items)+']</span>')

    def xref(self, m):
        key = self.targets[m[1]]
        value = key.split("-")[-1]
        if key.startswith("table-"):
            value = ROMAN[int(value)-1]
        return self.protect(f'<a class="crossref" href="#{key}">{value}</a>')

    def unit(self, src):
        src = re.sub(r"\\href\{(https://[^}]+)\}\{([^}]+)\}", lambda m: self.protect(
            f'<a href="{escape(m[1])}" rel="noopener noreferrer" target="_blank">{escape(m[2])}</a>'), src)
        src = re.sub(r"\\codehash\{([a-f0-9]{64})\}", lambda m: self.protect(
            "<code>"+m[1]+"</code>"), src)
        src = re.sub(r"\\cite\{([^}]+)\}", self.cite, src)
        src = re.sub(r"\\ref\{([^}]+)\}", self.xref, src)
        src = re.sub(r"\\pathsrc\{([^}]+)\}", lambda m: self.protect(path_link(m)), src)
        src = re.sub(r"\\vs\{(\d+)\}", r"Appendix~S\1", src)
        src = re.sub(r"\\paragraph\{(.*?)\}", r"\\emph{\1}", src)
        src = re.sub(r"\\rm ([a-zA-Z]+)", r"\\mathrm{\1}", src)
        src = src.replace(r"{\mathrm{g}\,cm^{-3}}", r"{\mathrm{g\,cm}^{-3}}")
        src = re.sub(r"\\label\{[^}]+\}", "", src)
        self.parts.append(src.strip())
        return "ZZZUNIT%dZZZ" % (len(self.parts)-1)

    def table(self, src, caption):
        raw = src.split(r"\begin{tabular}", 1)[1].split("\n", 1)[1].split(r"\end{tabular}")[0]
        raw = re.sub(r"\\(?:toprule|bottomrule|midrule|hline)", "", raw)
        rows = [r.strip().split("&") for r in raw.split(r"\\") if r.strip()]
        require(len(rows) >= 2 and all(len(r) == len(rows[0]) for r in rows), "Broken table")
        def row(r, th=False):
            cell = 'th scope="col"' if th else "td"
            return "<tr>"+"".join(f'<{cell}>{self.unit(c)}</{cell[:2]}>' for c in r)+"</tr>"
        return ('<div class="table-wrap" tabindex="0" role="region" aria-label="Data table"><table>'
                + (f'<caption>{caption}</caption>' if caption else "")
                + "<thead>"+row(rows[0], True)+"</thead><tbody>"
                + "".join(row(r) for r in rows[1:])+"</tbody></table></div>")

    def block(self, item):
        src, uid = item["src"], item["id"]
        if src.startswith((r"\begin{figure}", r"\begin{table}", r"\begin{table*}")):
            cap = re.search(r"\\caption\{(.*)\}\s*\\label", src, re.S)[1]
            caption = "<strong>"+item["label"]+".</strong> "+self.unit(cap)
            if uid.startswith("table-"):
                return self.table(src, caption)
            name = re.search(r"figures/(fig\d)\.pdf", src)[1]
            return (f'<figure><img src="guide/{name}.png" alt="{escape(ALT[name])}">'
                    f'<figcaption>{caption}</figcaption></figure>')
        src = re.sub(r"^\\partpage\{\d+\}\{[^}]+\}\s*", "", src)
        sub = re.match(r"\\sub\{([^}]+)\}", src)
        out = []
        if sub:
            out.append("<h3>"+escape(sub[1])+"</h3>")
            src = src[sub.end():]
        def prose(raw):
            for p in re.split(r"\n\s*\n", raw.strip()):
                if p.strip():
                    out.append("<p>"+self.unit(p)+"</p>")
        stop = 0
        for match in re.finditer(DISPLAY+r"|\\begin\{center\}.*?\\end\{center\}|\\code\{[^}]+\}", src, re.S):
            prose(src[stop:match.start()])
            piece = match[0]
            stop = match.end()
            if piece.startswith(r"\code"):
                out.append('<div class="replay"><strong>Replay</strong><code>'+escape(piece[6:-1])+
                           '</code><button class="link copy-run" type="button" hidden>Copy</button></div>')
            elif piece.startswith(r"\begin{center}"):
                out.append(self.table(piece, ""))
            else:
                number = ""
                if match[1] in ("equation", "align") and uid != "masses":
                    self.equations += 1
                    number = ("S" if self.supplement else "")+str(self.equations)
                eq = f'<span class="eq-label">({number})</span>' if number else ""
                out.append('<div class="equation'+(' free' if not number else '')+'">'
                           '<div class="display" role="group" aria-label="Formula'+
                           (' '+number if number else '')+'" tabindex="0">'+self.unit(piece)+'</div>'+eq+'</div>')
        prose(src[stop:])
        return "\n".join(out)

    def convert(self, cards):
        macros = TEX + (PAPER / "layout.tex").read_text()
        defs = "\n".join(re.findall(r"^\\newcommand\{\\(?:I|Q|ep|av|Ms|dif|pd)\}.*$", macros, re.M))
        tex = defs+"\n\\begin{document}\n"+("\n\n"+MARK+"\n\n").join(self.parts)+"\n\\end{document}"
        block = pandoc(tex, "latex", "html5", "--math-method=mathml")
        require('class="math ' not in block and "data-reference=" not in block, "Failed math or reference")
        units = block.strip().split(f"<p>{MARK}</p>")
        require(len(units) == len(self.parts), "Lost a passage in conversion")
        cooked = []
        for i, text in enumerate(units):
            text = text.strip()
            require(text.startswith("<p>") and text.endswith("</p>") and text.count("<p>") == 1,
                    "Unexpected Pandoc block "+self.parts[i][:50])
            text = text[3:-4]
            require(text.count('<math display="inline"') == self.parts[i].count("$")//2, self.parts[i][:60])
            text = text.replace("<mtable>", '<mtable displaystyle="true">')
            # Link section numbers in prose only, leaving the TeX annotations intact.
            def link(m):
                n = m[1]
                target = ("#" if self.supplement else "appendix.html#")+"s"+n
                return f'<a class="crossref" href="{target}">S{n}</a>'
            spans = re.split(r"(<math .*?</math>)", text, flags=re.S)
            for k in range(0, len(spans), 2):
                spans[k] = re.sub(r"\bS(1[01]|[1-9])\b", link, spans[k])
            text = re.sub(r"ZZZLINK(\d+)ZZZ", lambda m: self.inlines[int(m[1])], "".join(spans))
            text = re.sub(r"</math>([.,])", "</math>\u2060"+r"\1", text)
            cooked.append(text)
        return re.sub(r"ZZZUNIT(\d+)ZZZ", lambda m: cooked[int(m[1])], "\n".join(cards))


def read_edition(supplement):
    src = SUPP if supplement else TEX
    rows = list(appendix_parts() if supplement else paper_parts())
    require([r["lines"][0] for r in rows] == list(APPENDIX if supplement else ARTICLE),
            "Check annotations against current TeX line numbers")
    renderer = Renderer(rows, supplement)
    doc = "appendix" if supplement else "letter"
    pdf = PDF + (f'#page={rows[0]["page"]}' if supplement else "")
    cards, options = [], []
    for item in rows:
        uid, label, title = item["id"], item["label"], item["title"]
        heading = item.pop("heading")
        cls = "abstract" if uid == "abstract" else "illustration" if uid.startswith("fig-") else "text"
        if heading:
            options.append(f'<option value="{uid}">{escape(heading)}</option>')
            cls += " section-start"
        h2 = f'<h2>{escape(heading)}</h2>' if heading else ""
        cards.append(f'<div class="passage {cls}" id="{uid}" data-page="{item["page"]}">'
                     f'{h2}{renderer.block(item)}<button type="button" class="annotate" '
                     f'aria-label="{escape(label+" · "+title)}" aria-controls="margin" aria-expanded="false">'
                     '<svg aria-hidden="true"><use href="#note"/></svg></button></div>')
    converted = renderer.convert(cards)
    refs = ""
    if not supplement:
        refs = bibliography(renderer.cited)
        options.append('<option value="references">References</option>')
    require(renderer.equations == (5 if supplement else 11), "Equation count changed")
    require(converted.count('<math display="block"') == (23 if supplement else 15), "Lost display")
    require(converted.count('<math display="inline"') == src.count("$")//2, "Lost inline math")
    require(converted.count("<table>") == (7 if supplement else 3), "Lost table")
    require(converted.count('class="cite"') == src.count(r"\cite{"), "Lost a citation")
    index = (ROOT / "index.html").read_text(encoding="utf-8")
    top = index.split("<body>")[1].split("</header>")[0].strip()+"</header>"
    for tab in ("experiment", "prediction", "proof", "review"):
        top = top.replace(f'href="#{tab}"', f'href="index.html#{tab}"')
    top = top.replace(f'href="{doc}.html"', f'href="{doc}.html" aria-current="page"')
    page = (HERE / "letter-template.html").read_text(encoding="utf-8")
    related = ('<p class="related"><a href="letter.html">Read the paper</a> · '
               f'<a href="{pdf}">Open the PDF at S1 ↗</a></p>' if supplement else "")
    data = dict(HEADER=top, EDITION=sha256(src.encode()).hexdigest(), DOC=doc, PDF=pdf,
                PAPER_TITLE=escape(TITLE), AUTHOR=escape(META["author"]), EMAIL=META["email"],
                DATE=escape(META["date"]), KIND="Verification appendix" if supplement else "Revised manuscript",
                TITLE="Verification appendix" if supplement else escape(TITLE), RELATED=related,
                PASSAGES=converted, OPTIONS="\n".join(options), REFERENCES=refs,
                JSON=json.dumps(rows, ensure_ascii=False, separators=(",", ":")).replace("<", "\\u003c"))
    for name, value in data.items():
        page = page.replace(f"@@{name}@@", value)
    require("@@" not in page and "ZZZ" not in page, "Unfilled template field")
    print(f"{doc}.html · {len(rows)} review passages · {converted.count('<math ')} formulas")
    return ROOT / (doc+".html"), re.sub(r"^ +$", "", page, flags=re.M).encode("utf-8")


def figures():
    import pypdfium2
    for name in ALT:
        with pypdfium2.PdfDocument(PAPER / "figures" / (name+".pdf")) as pdf:
            require(len(pdf) == 1, "Expected a single plot")
            stream = io.BytesIO()
            pdf[0].render(scale=7).to_pil().save(stream, "PNG", optimize=True)
            yield HERE / (name+".png"), stream.getvalue()


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true", help="compare generated pages and images without writing")
    check = cli.parse_args().check
    for path, data in [read_edition(False), read_edition(True), *figures()]:
        if check:
            require(path.read_bytes() == data, f"Stale {path.name}")
        else:
            path.write_bytes(data)
