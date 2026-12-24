"""Build five volumes, the constituent papers of Volume I and one self-contained collection."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent.parent
SERIES = json.loads((ROOT / "metadata.json").read_text())
ARTICLES = [(ROOT / d, json.loads((ROOT / d / "metadata.json").read_text()))
            for d in SERIES["papers"]]


INDEX = {"source": "computations-index.tex", "pdf": "computations-index.pdf",
         "number": "", "short_title": "Computational index"}
OPENING = {"source": "introduction.tex", "pdf": "introduction.pdf",
           "number": "", "short_title": "General introduction"}
PAPERS = [m["number"] for _, m in ARTICLES]


def check_proof_order(status):
    """Trace all registered proofs and evidence, including intermediate nodes in the notes."""
    from collections import defaultdict, deque

    graph = status["graph"]
    nodes = {node["id"]: node for node in graph["nodes"]}
    for topic in status["topics"]:
        nodes.update((node["id"], node) for node in topic["results"])

    prefix = "../" + ROOT.relative_to(REPO).as_posix() + "/"
    folders = {prefix + folder + "/": i for i, folder in enumerate(SERIES["papers"])}
    roots = [dict() for _ in ARTICLES]
    locations = defaultdict(set)
    edges = defaultdict(set)

    def index(path):
        if not path.startswith(prefix):
            return None
        return next((i for folder, i in folders.items() if path.startswith(folder)), None)

    def record(key, path, *, start=False):
        i = index(path)
        if i is not None:
            locations[key].add(path)
            if start:
                roots[i].setdefault(key, path)

    # A note can aggregate several conclusions. The exact declaration is
    # what the paper must prove, even if its own proof lives in a supplement.
    for doc in graph["coverage"]["documents"]:
        path = doc["path"]
        i = index(path)
        if i is None:
            continue
        for statement in doc["statements"]:
            for key in statement["nodes"]:
                record(key, path, start=True)
        if doc["role"] == "manuscript":
            for key in doc["claims"] + doc["dependencies"]:
                roots[i].setdefault(key, path)

    for key, node in nodes.items():
        # Check evidence even for imported results. Later applications
        # belong in the citation inventory, not among their prerequisites.
        for source in node.get("sources", []):
            record(key, source["path"], start=node.get("kind") != "source")
        if node.get("canonical_source"):
            record(key, node["canonical_source"], start=True)

    def rule_edges(rule):
        key = rule["conclusion"]
        edges[key].update(rule["premises"])
        record(key, rule.get("proof", {}).get("path", ""), start=True)

    for rule in graph["implications"]:
        rule_edges(rule)
    for group in graph["equivalences"]:
        for direction in group["directions"]:
            rule_edges(direction)
    for link in graph["proof_links"]["links"]:
        record(link["conclusion"], link["source_path"], start=True)
        record(link["dependency"], link["dependency_path"])
        edges[link["conclusion"]].add(link["dependency"])

    for i, starts in enumerate(roots):
        if not starts:
            raise ValueError(f"No recorded mathematical sources for {PAPERS[i]}")
        # Follow every route, not just one successful derivation. A shared
        # premise or an equivalence cycle only needs visiting once per unit.
        queue = deque((key,) for key in starts)
        seen = set(starts)
        while queue:
            chain = queue.popleft()
            key = chain[-1]
            if key not in nodes:
                raise ValueError(f"Unknown proof input {key}")
            for path in sorted(locations[key]):
                if index(path) > i:
                    raise ValueError(
                        f"Forward proof dependency {PAPERS[i]} -> {PAPERS[index(path)]}: "
                        f"{starts[chain[0]][len(prefix):]} -> {' -> '.join(chain)} "
                        f"-> {path[len(prefix):]}")
            for dependency in sorted(edges[key] - seen):
                seen.add(dependency)
                queue.append(chain + (dependency,))
        print(f"{PAPERS[i]} checked {len(seen)} proof and evidence nodes")


def check_chapters(status, chapters):
    """Make every included chapter a starting point for the proof-order check."""
    docs = {doc["path"]: doc for doc in status["graph"]["coverage"]["documents"]}
    for chapter in sorted(chapters):
        key = "../" + chapter.relative_to(REPO).as_posix()
        doc = docs.get(key)
        if not doc or doc["role"] != "manuscript" or not doc["claims"]:
            raise ValueError(f"Missing manuscript claims for {key}")


def check_order():
    """Check labels, citations and transitive proof dependencies against the research graph."""
    if PAPERS != ["I.1", "I.2", "I.3", "II", "III", "IV", "V"]:
        raise ValueError("Unexpected order of the Hecke manuscripts")
    labels = {}
    groups = {}
    texts = []
    chapters = set()
    for folder, meta in ARTICLES:
        number = meta["number"]
        main = (folder / meta["source"]).read_text()
        inputs = set(re.findall(r"\\input\{([^/{}]+\.tex)\}", main))
        if inputs != {p.name for p in folder.glob("*.tex") if p.name != meta["source"]}:
            raise ValueError(f"{number} has missing or unreferenced TeX files.")
        chapters.update(folder / name for name in inputs if name != "bibliography.tex")
        source = main + "\n" + "\n".join((folder / f).read_text() for f in sorted(inputs))
        texts.append(source)
        for key in re.findall(r"\\label\{([^}]+)\}", source):
            if key in labels:
                raise ValueError(f"Duplicate series label {key}")
            labels[key] = number
        for group in re.findall(r"\\label\{(?:group:p)(\d+)\}", source):
            groups[group] = number
        for group in re.findall(r"\\input\{P(\d+)\.tex\}", main):
            groups[group] = number
    # P7 and P8 live with the research notes on deformation comparison.
    expected = {"1": "I.2", "2": "I.1", "3": "I.2", "4": "II",
                "5": "III", "6": "III", "9": "I.3", "10": "I.2",
                "11": "III", "12": "I.2", "13": "I.2", "14": "IV"}
    if groups != expected:
        raise ValueError(f"Unexpected supplementary proof locations: {groups}")
    for number, source in zip(PAPERS, texts):
        targets = {labels[k] for k in re.findall(r"\\xref\{([^}]+)\}", source)}
        targets.update("I." + n for n in re.findall(r"\b[Pp]aper[ ~]+([1-3])\b", source) if "I." + n != number)
        targets.update(n for n in re.findall(r"\bVolume[ ~]+(II|III|IV|V)\b", source)
                       if n != number)
        targets.update(groups[k] for k in re.findall(r"\bP(\d+)\b", source)
                       if k in groups and number != groups[k])
        if not targets.issubset(PAPERS[:PAPERS.index(number)]):
            raise ValueError(f"Forward or self-reference in Paper {number} to {targets}")
        print(number, "uses", ", ".join(p for p in PAPERS if p in targets) or "no other paper")
    status = json.loads((REPO / "research/MATH_STATUS.json").read_bytes())
    check_chapters(status, chapters)
    check_proof_order(status)


def changes():
    """Compare Hecke notes and computation inputs with this edition."""
    paths = ["research/arithmetic/HECKE*.md",
             "research/arithmetic/hecke-slice-profiles"]
    base = SERIES["mathematical_snapshot"]
    print("Changes since the series snapshot at", base[:9], flush=True)
    subprocess.run(["git", "diff", "--stat", base, "--", *paths], cwd=REPO, check=True)
    subprocess.run(["git", "ls-files", "--others", "--exclude-standard", "--", *paths],
                   cwd=REPO, check=True)


def article(folder, meta, out, passes=3):
    env = dict(os.environ, SOURCE_DATE_EPOCH="1797897600", FORCE_SOURCE_DATE="1")
    pdf = Path(meta["pdf"])
    source = meta["source"]
    if passes > 1:
        # Use the same TeX bytes for the distributed PDF and the standalone source.
        source = pdf.with_suffix(".tex").name
        (out / source).write_text(standalone(folder, meta))
        folder = out
    cmd = ["pdflatex", "-halt-on-error", "-interaction=nonstopmode", "-file-line-error",
           "-jobname=" + pdf.stem, "-output-directory=" + str(out), source]
    for _ in range(passes):
        run = subprocess.run(cmd, env=env, cwd=folder, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT)
        if run.returncode:
            raise RuntimeError(run.stdout[-2300:].decode(errors="replace"))
    log = (out / pdf.with_suffix(".log")).read_text(errors="replace")
    if passes > 1:
        issues = re.compile(r"Overfull|LaTeX Warning|Package .* Warning|Missing character|"
                            r"Missing cross-reference|pdfTeX warning")
        problems = [line for line in log.splitlines() if issues.search(line)]
        printed = [key for key, _, _ in reference_rectangles(log)]
        expected = re.findall(r"\\xref\{([^}]+)\}", (folder / source).read_text())
        if sorted(printed) != sorted(expected):
            problems.append("Cross-reference positions differ from the standalone source")
        if problems:
            raise RuntimeError(f"{pdf}\n" + "\n".join(problems))
    return out / pdf


def labels(out):
    """Resolve cross-paper numbers from actual TeX labels without external PDF paths."""
    table, needed = {}, set()
    for folder, meta in ARTICLES:
        aux = (out / meta["pdf"]).with_suffix(".aux").read_text()
        for key, n in re.findall(r"\\newlabel\{([^}]+)\}\{\{([^}]*)\}", aux):
            table.setdefault(key, []).append(meta["number"] + "." + n)
        for f in folder.glob("*.tex"):
            needed.update(re.findall(r"\\xref\{([^}]+)\}", f.read_text()))
    lines = ["% Cross-references between papers."]
    for extra in (OPENING, INDEX):
        needed.update(re.findall(r"\\xref\{([^}]+)\}", (ROOT / extra["source"]).read_text()))
    for key in sorted(needed):
        values = table.get(key, [])
        if len(values) != 1 or values[0].endswith("."):
            raise ValueError(f"Unresolved cross-reference {key} {values}")
        lines.append(r"\serieslabel{" + key + "}{" + values[0] + "}")
    return "\n".join(lines) + "\n"


def collection_entries():
    questions = [
        "How can arithmetic information reconstruct a Hecke algebra?",
        "How does integral structure manifest itself geometrically?",
        "What can we recover about rational points and ranks?",
        "What laws govern arithmetic configurations as they grow?",
        "How much arithmetic can remain hidden from every rational component?",
    ]
    entries = [(ROOT, OPENING)]
    for vol, question in zip(SERIES["volumes"], questions, strict=True):
        entries.append((ROOT, {"number": vol["number"], "short_title": vol["title"],
                               "question": question}))
    entries.append((ROOT, INDEX))
    return entries


def cover_template(first):
    source = r"""\documentclass[a4paper,11pt]{article}
\usepackage[T1]{fontenc}
\usepackage[margin=30mm]{geometry}
\usepackage{amsmath}
\usepackage[sc]{mathpazo}
\pdfmapfile{=Raleway.map}
\usepackage{microtype,graphicx,xcolor}
\linespread{1.035}
\newcommand{\coverline}[4]{%
  {\normalfont\fontfamily{Raleway-LF}\fontseries{#1}\fontsize{#2}{11}\selectfont
   \textls[#3]{\MakeUppercase{#4}}\par}}
\newcommand{\cmface}{\normalfont\fontfamily{cmr}\selectfont}
\newcommand{\smallhead}[1]{{\centering\cmface\large\scshape #1\par}}
\pagestyle{empty}
\setlength{\parindent}{0pt}
\newwrite\positions
\immediate\openout\positions=contents.pos
\newcommand{\entry}[4]{%
  \noindent\pdfsavepos
  \write\positions{\the\pdflastxpos\space\the\pdflastypos}%
  \makebox[2.5em][l]{\cmface #1}\textsc{#2}\enspace\hfill\enspace #3\par
  \if\relax\detokenize{#4}\relax\else
    \vspace{2pt}{\small\itshape\noindent\hspace*{2.72em}#4\par}%
    \vspace{16pt}%
  \fi}
\begin{document}
\vspace*{6pt}
{\centering
  % COVER
  \coverline{m}{8.3}{132}{Roy van Rijn}
  \vspace{3pt}\rule{26pt}{.40pt}\par}
\vspace{26pt}
\smallhead{Contents}
\vspace{15pt}
% ENTRIES
\vspace{19pt}
{\centering\rule{4em}{.35pt}\par}
\vspace{18pt}
% ROUTE
\vfill
{\centering\footnotesize\itshape
Page numbers here refer to this copy. Each text retains its own pagination.\par}
\end{document}
"""
    if first:
        heading = r"""\coverline{m}{7.8}{120}{Volume I}
  \vspace{3pt}
  {\color[gray]{.265}\coverline{m}{7.95}{116}{Hecke Algebras and Arithmetic at 2}}
  \vspace{23pt}
  \coverline{l}{17.1}{100}{Reconstruction and Structure}
  \vspace{26pt}"""
        route = r"""{\centering\cmface\large\scshape The example at 431\par}
\[
  \begin{aligned}
    E_0 \colon\quad &y^2+xy=x^3-1,\\
    E_1 \colon\quad &y^2+xy+y=x^3-x^2-9x-8.
  \end{aligned}
\]
\begin{quotation}
\noindent
The local algebra has dimension four. The good odd traces
see only three directions. Paper 1 recovers the missing direction
from the ordinary unit. Paper 2 follows the signs as the level grows.
Paper 3 asks which products can be read from fields and which
relations survive an integral comparison.
\end{quotation}"""
    else:
        heading = r"""\coverline{m}{7.8}{132}{In five volumes}
  \vspace{18pt}
  \coverline{l}{16.2}{100}{Hecke Algebras and}
  \vspace{10pt}
  \coverline{l}{16.2}{100}{Arithmetic at 2}
  \vspace{8pt}{\small\itshape % SUMMARY\par}\vspace{13pt}"""
        heading = heading.replace("% SUMMARY", SERIES["summary"].rstrip("."))
        source = source.replace(r"\vspace{16pt}", r"\vspace{11pt}")
        source = source.replace(r"\hfill\enspace #3\par", r"\hfill\enspace #3\par\smallskip")
        route = r"""{\centering\cmface\large\scshape Two curves at 431\par}
\begin{quotation}
\noindent
The two curves have the same point counts modulo two at good odd
primes. Do the same points of order two reduce to the identity?
The opening calculation follows both curves. The epilogue returns
to the second, over every finite subfield of a single tower.
\end{quotation}"""
    source = source.replace("% COVER", heading).replace("% ROUTE", route)
    return source


def index(items, docs, folder, first):
    """Typeset the collection in the articles' fonts, recording the row positions."""
    from pypdf import PdfReader

    targets, rows = [], []
    page = 1  # Page zero is this contents page.
    for (_, meta), doc in zip(items, docs, strict=True):
        question = meta.get("question", "")
        targets.append((page, 20 if question else 3))
        rows.append(r"\entry{%s}{%s}{%d}{%s}" % (
            meta["number"], meta["short_title"].replace("–", "--"), page+1, question))
        if meta["number"] == "V":
            # The epilogue is part of V. The index is separate back matter.
            closing, = [item for item in doc.outline
                        if not isinstance(item, list) and item.title.startswith("Epilogue.")]
            target = page + doc.get_destination_page_number(closing)
            targets.append((target, 3))
            rows.append(r"\entry{}{%s}{%d}{}" % (closing.title, target+1))
        page += len(doc.pages)

    source = cover_template(first)
    (folder / "contents.tex").write_text(source.replace("% ENTRIES", "\n".join(rows)))
    run = subprocess.run(
        ["pdflatex", "-halt-on-error", "-interaction=nonstopmode", "contents.tex"],
        env=dict(os.environ, SOURCE_DATE_EPOCH="1797897600", FORCE_SOURCE_DATE="1"),
        cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if run.returncode or b"Overfull" in run.stdout or b"Warning:" in run.stdout:
        raise RuntimeError(run.stdout[-2300:].decode(errors="replace"))
    cover = PdfReader(folder / "contents.pdf")
    if len(cover.pages) != 1:
        raise ValueError("The collection contents must fit on one page.")
    width = float(cover.pages[0].mediabox.width)
    coords = (folder / "contents.pos").read_text().splitlines()
    links = []
    for (page, depth), row in zip(targets, coords, strict=True):
        # pdfTeX reports scaled points measured from the lower left.
        x, y = (int(sp) / 65536 * 72 / 72.27 for sp in row.split())
        links.append((page, (x, y-depth, width-x, y+11)))
    return cover.pages[0], links


def reference_targets(folder):
    """Match the TeX label to the actual hyperref anchor, including starred results."""
    needed = set(re.findall(r"\\serieslabel\{([^}]+)\}", (ROOT / "references.tex").read_text()))
    targets = {}
    for _, meta in ARTICLES:
        aux = (folder / meta["pdf"]).with_suffix(".aux").read_text()
        for key, anchor in re.findall(r"^\\newlabel\{([^}]+)\}.*\}\{([^{}]+)\}\{\}\}$", aux, re.M):
            if key in needed:
                targets[key] = meta["number"] + "." + anchor
    if missing := needed - targets.keys():
        raise ValueError(f"No hyperref destination for {sorted(missing)}")
    return targets


def reference_rectangles(log):
    """Read both edges of each printed reference from the last pdfTeX pass."""
    marks = re.findall(r"^series-pos (\S+) (\d+) (\d+) (\d+)$", log, re.M)
    for left, right in zip(marks[::2], marks[1::2], strict=True):
        key, page, x, y = left
        if left[:2] != right[:2] or y != right[3] or int(x) >= int(right[2]):
            raise ValueError(f"Unmatched reference positions {left}, {right}")
        unit = 72 / (65536 * 72.27)
        baseline = int(y) * unit
        yield key, int(page)-1, (int(x)*unit, baseline-2, int(right[2])*unit, baseline+8)


def bind(items, files, out, *, first=False):
    from pypdf import PdfReader, PdfWriter
    from pypdf.annotations import Link
    from pypdf.generic import NameObject, TextStringObject

    docs = [PdfReader(path) for path in files]
    cover, links = index(items, docs, out.parent, first)
    writer = PdfWriter()
    title = SERIES["title"] + (". Volume I. " + SERIES["volumes"][0]["title"] if first else "")
    writer.add_metadata({"/Title": title, "/Author": SERIES["author"]["name"]})
    writer.add_page(cover)
    starts = []
    targets = reference_targets(out.parent)
    for (_, meta), doc in zip(items, docs, strict=True):
        starts.append(len(writer.pages))
        print(meta["number"], len(doc.pages), "pages  ", meta["short_title"])
        writer.append(doc, outline_item=(meta["number"] + ". " if meta["number"] else "")
                      + meta["short_title"])
    for page, rect in links:
        writer.add_annotation(0, Link(rect=rect, target_page_index=page))
    # Volume I already contains the links between its three papers.
    # Other units are linked here so their separate PDFs have no external dependencies.
    for file, start in zip(files, starts, strict=True):
        if file.name == "volume-i.pdf":
            continue
        log = file.with_suffix(".log").read_text(errors="replace")
        for key, page, rect in reference_rectangles(log):
            link = writer.add_annotation(start + page, Link(rect=rect, target_page_index=0))
            link[NameObject("/Dest")] = TextStringObject(targets[key])
    writer.write(out)
    check = PdfReader(out)
    assert len(check.pages[0]["/Annots"]) == len(links)
    assert len(check.pages) == 1 + sum(len(doc.pages) for doc in docs)
    destinations = check.named_destinations
    for i, current in enumerate(check.pages, 1):
        for link in current.get("/Annots", []):
            target = link.get_object().get("/Dest")
            if isinstance(target, str) and target not in destinations:
                raise ValueError(f"Unknown cross-paper destination on page {i}: {target}")
            action = link.get_object().get("/A", {})
            if action.get("/S") == "/GoToR":
                raise ValueError(f"{out.name} page {i} links to another PDF")
            if action.get("/S") == "/GoTo" and isinstance(action.get("/D"), str):
                if action["/D"] not in destinations:
                    raise ValueError(f"Unknown destination on page {i}: {action['/D']}")
    for doc, page in zip(docs, starts, strict=True):
        for key, dest in doc.named_destinations.items():
            assert check.get_destination_page_number(destinations[key]) == (
                page + doc.get_destination_page_number(dest)), key


def standalone(folder, meta):
    """Expand the sources so that the paper compiles on its own."""
    table = (ROOT / "references.tex").read_text().splitlines()
    main = (folder / meta["source"]).read_text()

    def embed(match):
        path = (folder / match[1]).resolve()
        if not path.is_relative_to(ROOT):
            raise ValueError(f"Outside the series: {path}")
        if path.name == "references.tex":
            return "% Include cited labels here"
        return path.read_text()

    source = re.sub(r"\\input\{([^}]+)\}", embed, main)
    if r"\input{" in source:
        raise ValueError("Nested input in " + meta["source"])
    keys = set(re.findall(r"\\xref\{([^}]+)\}", source))
    rows = [r for r in table if any("{" + k + "}" in r for k in keys)]
    if len(rows) != len(keys):
        raise ValueError("Missing labels for " + meta["pdf"])
    source = source.replace("% Include cited labels here", "\n".join(rows))
    return source


# Single-document pdfLaTeX export. All article labels share one namespace,
# while each article retains its own contents, page numbers and bibliography.
MONOGRAPH = r"""
\usepackage{bookmark,zref-abspage}
\hypersetup{pdftitle={Hecke Algebras and Arithmetic at 2},bookmarksdepth=1}
\title{Hecke Algebras and Arithmetic at 2}
\author{Roy van Rijn}
\date{}

% Each local contents list lives in the normal LaTeX .aux file.
\makeatletter
\newcommand{\booktocline}[2]{\csgappto{booktoc@#1}{#2}}
\let\regularaddtocontents\addtocontents
\renewcommand{\addtocontents}[2]{%
  \ifstrequal{#1}{toc}{%
    \protected@write\@auxout
        {\let\label\@gobble\let\index\@gobble\let\glossary\@gobble
         \let\protected@file@percent\@empty}%
        {\string\booktocline{\bookid}{#2}}%
  }{\regularaddtocontents{#1}{#2}}}
\newcommand{\booktarget}[1]{%
  \phantomsection\label{book:#1}\zref@labelbyprops{book:#1}{abspage}}
\newcommand{\bookpage}[1]{\zref@extractdefault{book:#1}{abspage}{1}}
\newcommand{\bookstart}[3]{%
  \normalsize % geometry restores the class baselineskip at a change of margins.
  \def\bookid{#1}\setcounter{page}{1}%
  \setcounter{section}{0}\setcounter{equation}{0}\setcounter{theorem}{0}%
  \setcounter{conjecture}{0}\setcounter{figure}{0}\setcounter{table}{0}\setcounter{footnote}{0}%
  \renewcommand{\thesection}{\arabic{section}}%
  \ifnum#2=1\relax
    \def\toclevel@section{2}\def\toclevel@subsection{3}\bookmarksetup{depth=2}%
  \fi
  \booktarget{#1}\pdfbookmark[#2]{#3}{book.#1}}
\makeatother
% The number after the volume or paper prefix comes from the actual theorem.
\newcommand{\xref}[2]{\mbox{\hyperref[#2]{\textup{#1.\ref*{#2}}}}}

\newcommand{\coverline}[4]{%
  {\raleway[#1]{#2}\caps[#3]{#4}\par}}
\newcommand{\cmface}{\normalfont\fontfamily{cmr}\selectfont}
\newcommand{\smallhead}[1]{{\centering\cmface\large\scshape #1\par}}
\newcommand{\entry}[4]{%
  \noindent\hyperref[book:#1]{\makebox[\linewidth][l]{%
    \makebox[2.5em][l]{\cmface #2}\textsc{#3}\enspace\hfill\enspace
    \ifvolumeone\number\numexpr\bookpage{#1}-\bookpage{I}+1\relax
    \else\bookpage{#1}\fi}}\par
  \ifvolumeone\else\smallskip\fi
  \ifstrempty{#4}{}{%
    \vspace{2pt}{\small\itshape\noindent\hspace*{2.72em}#4\par}%
    \ifvolumeone\vspace{16pt}\else\vspace{11pt}\fi}}
\newif\ifvolumeone
\begin{document}
"""

FONTS = r"""% Use Helvetica when the Raleway Type 1 fonts are not installed.
\newcommand{\fallbackhead}[2][m]{%
  \normalfont\fontfamily{phv}\fontseries{m}\fontsize{#2}{11}\selectfont}
\IfFileExists{T1Raleway-LF.fd}{\pdfmapfile{=Raleway.map}}{%
  \AtBeginDocument{\let\raleway\fallbackhead}}"""


def article_tex(folder, meta):
    """Inline a manuscript unit, retaining only commands local to that unit."""
    tex = standalone(folder, meta)
    head, body = tex.split(r"\begin{document}")
    setup = head.split(r"\hypersetup{pdftitle=")[1].split("\n", 1)[1]
    body, rest = body.split(r"\end{document}")
    if rest.strip():
        raise ValueError(f"Unexpected material after {meta['pdf']}")
    code = meta["number"] or Path(meta["pdf"]).stem
    sources = re.findall(r"\\serieslabel\{([^}]+)\}\{(I\.[123]|II|III|IV|V)\.", head)
    targets = dict(sources)
    body = re.sub(r"\\xref\{([^}]+)\}", lambda m: r"\xref{" + targets[m[1]] + "}{" + m[1] + "}", body)

    def bibliography(m):
        return m[1] + ",".join(code + "-" + key.strip() for key in m[2].split(",")) + "}"
    body = re.sub(r"(\\(?:cite|bibitem)(?:\[[^\]]*\])?\s*\{)([^{}]+)\}", bibliography, body)
    if code == "V":
        body = body.replace(r"\phantomsection" + "\n" + r"\addcontentsline{toc}{section}{Epilogue.",
                            r"\booktarget{epilogue}" + "\n" + r"\addcontentsline{toc}{section}{Epilogue.")
        if body.count(r"\booktarget{epilogue}") != 1:
            raise ValueError("Missing or repeated epilogue in Volume V")
    level = int(code.startswith("I."))
    title = (code + ". " if meta["number"] else "") + meta["short_title"]
    geometry = r"\newgeometry{hmargin=27.5mm,top=28mm,bottom=26mm,headsep=7mm}" if meta == INDEX else ""
    return f"""
% ===== {title} =====
{geometry}
\\begingroup
{setup}\\bookstart{{{code}}}{{{level}}}{{{title}}}
{body.strip()}
\\clearpage
\\endgroup
"""


def monograph_cover(items, first):
    """Both linked contents pages use the same wording as the PDF binder."""
    rows = []
    for _, meta in items:
        number = meta["number"]
        key = number or Path(meta["pdf"]).stem
        rows.append(r"\entry{%s}{%s}{%s}{%s}" % (
            key, number, meta["short_title"].replace("–", "--"), meta.get("question", "")))
        if number == "V":
            rows.append(r"\entry{epilogue}{}{Epilogue. Returning to 431}{}")
    opening = (r"\volumeonetrue\bookstart{I}{0}{I. Reconstruction and Structure}" if first else "")
    return r"""
\newgeometry{margin=30mm}
\begingroup
\setlength{\parindent}{0pt}
\thispagestyle{empty}
""" + opening + "\n" + cover_template(first).split(r"\begin{document}")[1].split(
        r"\end{document}")[0].replace("% ENTRIES", "\n".join(rows)) + r"""
\clearpage
\endgroup
\restoregeometry
"""


def monograph():
    """Create one uploadable pdfLaTeX document with all five volumes."""
    pre = (ROOT / "signs.tex").read_text().split(r"\newcommand{\serieslabel}")[0]
    pre = pre.replace(r"\pdfmapfile{=Raleway.map}", FONTS)
    pre = pre.replace(r"\usepackage[bookmarksnumbered", r"\usepackage[hypertexnames=false,bookmarksnumbered")
    pre = pre.replace(r"\@starttoc{toc}", r"\csuse{booktoc@\bookid}")
    source = [r"""% Hecke Algebras and Arithmetic at 2 -- Roy van Rijn
% Generated by build.py --monograph from the five volumes. Edit their sources.
% Compile this single UTF-8 document with pdfLaTeX until references settle.
\RequirePackage{fix-cm}
\documentclass[11pt,a4paper]{article}
""", pre, MONOGRAPH, monograph_cover(collection_entries(), False), article_tex(ROOT, OPENING),
              monograph_cover(ARTICLES[:3], True)]
    source.extend(article_tex(*args) for args in ARTICLES)
    source.extend([article_tex(ROOT, INDEX), "\\end{document}\n"])
    tex = "".join(source)
    if re.search(r"\\(?:input|include|includegraphics|bibliography|includepdf)\b", tex):
        raise ValueError("The monograph still references an external source.")
    return tex



def write_monograph():
    target = ROOT / "sources" / Path(SERIES["pdf"]).with_suffix(".tex")
    target.parent.mkdir(exist_ok=True)
    target.write_text(monograph(), encoding="utf-8")
    print(target)


def export_sources(out):
    """Make each article a single compilable file with only the labels it cites."""
    source_zip = out / SERIES["source_bundle"]
    with zipfile.ZipFile(source_zip, "w") as archive:
        for folder, meta in ARTICLES + [(ROOT, OPENING), (ROOT, INDEX)]:
            source = standalone(folder, meta)
            name = Path(meta["pdf"]).with_suffix(".tex").name
            item = zipfile.ZipInfo(name, (2026, 12, 22, 0, 0, 0))
            item.create_system = 3
            item.external_attr = 0o100644 << 16
            archive.writestr(item, source.encode(), compress_type=zipfile.ZIP_DEFLATED)
    source_zip.replace(ROOT / source_zip.name)


def same_article(old, new):
    """pdfTeX includes its temporary build directory in the trailer identifier."""
    if not old.exists():
        return False

    def content(path):
        data = path.read_bytes()
        last = re.search(rb"startxref\s+(\d+)\s+%%EOF\s*\Z", data)
        if not last:
            return data
        start = int(last[1])
        # Only the matching ID pair in the final cross-reference section can vary.
        trailer = re.sub(rb"/ID \[<([0-9A-F]{32})> <\1>\]", b"/ID []", data[start:], count=1)
        return data[:start] + trailer

    return content(old) == content(new)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--order", action="store_true", help=check_order.__doc__)
    options.add_argument("--changes", action="store_true", help=changes.__doc__)
    options.add_argument("--article", choices=[m["number"] for _, m in ARTICLES])
    options.add_argument("--refresh-refs", action="store_true",
                         help="Recompute cross-paper numbers before building the collection.")
    options.add_argument("--monograph", action="store_true", help=monograph.__doc__)
    args = parser.parse_args()
    if args.changes:
        changes()
        return
    check_order()
    if args.order:
        return
    if args.monograph:
        write_monograph()
        return
    # Keep intermediate PDFs and TeX outside the manuscript inventory.
    scratch = REPO / ".scratch"
    scratch.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=scratch, prefix="hecke-build-") as temp, ThreadPoolExecutor(5) as pool:
        out = Path(temp)
        selected = [(d, m) for d, m in ARTICLES if not args.article or args.article == m["number"]]
        refs = ROOT / "references.tex"
        if args.refresh_refs:
            list(pool.map(lambda p: article(*p, out, 1), ARTICLES))
            refs.write_text(labels(out))
        files = list(pool.map(lambda p: article(*p, out), selected))
        if not args.article:
            if refs.read_text() != labels(out):
                raise ValueError("Cross-paper numbers changed. Run build.py --refresh-refs.")
            idx = article(ROOT, INDEX, out)
            intro = article(ROOT, OPENING, out)
            series = out / SERIES["pdf"]
            volume_one = ROOT / SERIES["volumes"][0]["pdf"]
            first = out / volume_one.name
            bind(ARTICLES[:3], files[:3], first, first=True)
            entries = collection_entries()
            bind(entries, [intro, first, *files[3:], idx], series)
            if not same_article(ROOT / OPENING["pdf"], intro):
                intro.replace(ROOT / OPENING["pdf"])
            first.replace(volume_one)
            export_sources(out)
            write_monograph()
            if not same_article(ROOT / INDEX["pdf"], idx):
                idx.replace(ROOT / INDEX["pdf"])
            series.replace(ROOT / SERIES["pdf"])
        for src, (d, m) in zip(files, selected):
            if not same_article(d / m["pdf"], src):
                src.replace(d / m["pdf"])


if __name__ == "__main__":
    main()
