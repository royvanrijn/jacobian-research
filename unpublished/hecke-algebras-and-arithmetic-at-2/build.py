"""Build five volumes, the constituent papers of Volume I and two collected editions."""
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

    prefix = "../unpublished/" + ROOT.name + "/"
    folders = {d.name: i for i, (d, _) in enumerate(ARTICLES)}
    roots = [dict() for _ in ARTICLES]
    locations = defaultdict(set)
    edges = defaultdict(set)

    def index(path):
        if not path.startswith(prefix):
            return None
        return folders.get(path[len(prefix):].split("/")[0])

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
    if set(groups) != {str(j) for j in range(1, 15)}:
        raise ValueError("Check the locations of P1 through P14")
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


def article(folder, meta, out, passes=3, *, text=None):
    env = dict(os.environ, SOURCE_DATE_EPOCH="1797897600", FORCE_SOURCE_DATE="1")
    pdf = Path(meta["pdf"])
    source = meta["source"]
    if passes > 1:
        # Use the same TeX bytes for the distributed PDF and the standalone source.
        source = pdf.with_suffix(".tex").name
        (out / source).write_text(text or standalone(folder, meta))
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


def index(items, docs, folder, first, reading):
    """Typeset the collection in the articles' fonts, recording the row positions."""
    from pypdf import PdfReader

    pages, rows = [], []
    page = 1
    for (_, meta), doc in zip(items, docs, strict=True):
        pages.append(page)
        rows.append(r"\entry{%s}{%s}{%d}{%s}" % (
            meta["number"], meta["short_title"].replace("–", "--"), page+1, meta.get("question", "")))
        page += len(doc.pages)
    if not first:
        # Keep the conclusion in the final volume and link to it from the series.
        last = docs[-1]
        closing, = [item for item in last.outline
                    if not isinstance(item, list) and item.title.startswith("Epilogue.")]
        target = pages[-1] + last.get_destination_page_number(closing)
        pages.append(target)
        rows.append(r"\entry{}{%s}{%d}{}" % (closing.title, target+1))

    source = r"""\documentclass[a4paper,11pt]{article}
\usepackage[T1]{fontenc}
\usepackage[margin=30mm]{geometry}
\usepackage{amsmath}
\usepackage[sc]{mathpazo}
\pdfmapfile{=marcellus.map}
\usepackage{microtype,graphicx}
\linespread{1.035}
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
  {\normalfont\fontfamily{Mrcls-LF}\fontseries{m}\fontsize{7.8}{11}\selectfont\textls[132]{\MakeUppercase{% SCOPE}}\par}
  \vspace{15pt}
  {\normalfont\fontfamily{Mrcls-LF}\fontseries{m}\fontsize{% TITLE SIZE}{21}\selectfont\textls[100]{HECKE ALGEBRAS AND}\par
   \vspace{3pt}\textls[100]{ARITHMETIC AT 2}\par}
  \vspace{15pt}
  {\normalfont\fontfamily{Mrcls-LF}\fontseries{m}\fontsize{8.35}{11}\selectfont\textls[132]{ROY VAN RIJN}\par}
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
        scope = "Volume I. Reconstruction and Structure"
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
        scope = "In five volumes"
        source = source.replace(r"\vspace{15pt}" + "\n  " + r"{\normalfont\fontfamily{Mrcls-LF}\fontseries{m}\fontsize{8.35}",
                                r"\vspace{8pt}{\small\itshape " + SERIES["summary"].rstrip(".") +
                                r"\par}\vspace{13pt}" + "\n  " +
                                r"{\normalfont\fontfamily{Mrcls-LF}\fontseries{m}\fontsize{8.35}")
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
    if reading and not first:
        scope = "Main edition in five volumes"
        route += r"""\begin{quotation}\small
\noindent Keep the complete edition beside this file. The proof guides
link to P1--P14 and the four Bianchi appendices and give their PDF
page numbers in the complete edition.
\end{quotation}"""
    source = source.replace("% TITLE SIZE", "17.4" if first else "16.2")
    source = source.replace("% SCOPE", scope).replace("% ROUTE", route)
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
    for page, row in zip(pages, coords, strict=True):
        # pdfTeX reports scaled points measured from the lower left.
        x, y = (int(sp) / 65536 * 72 / 72.27 for sp in row.split())
        depth = 20 if len(links) < len(items) and items[len(links)][1].get("question") else 3
        links.append((page, (x, y-depth, width-x, y+11)))
    return cover.pages[0], links


def bind(items, files, out, *, first=False, reading=False):
    from pypdf import PdfReader, PdfWriter
    from pypdf.annotations import Link

    docs = [PdfReader(path) for path in files]
    cover, links = index(items, docs, out.parent, first, reading)
    writer = PdfWriter()
    title = SERIES["title"] + (". Volume I. " + SERIES["volumes"][0]["title"] if first else "")
    if reading:
        title += ". Main edition"
    writer.add_metadata({"/Title": title, "/Author": SERIES["author"]["name"]})
    writer.add_page(cover)
    for (_, meta), doc in zip(items, docs, strict=True):
        print(meta["number"], len(doc.pages), "pages  ", meta["short_title"])
        writer.append(doc, outline_item=(meta["number"] + ". " if meta["number"] else "")
                      + meta["short_title"])
    for page, rect in links:
        writer.add_annotation(0, Link(rect=rect, target_page_index=page))
    writer.write(out)
    check = PdfReader(out)
    assert len(check.pages[0]["/Annots"]) == len(links)
    assert len(check.pages) == 1 + sum(len(doc.pages) for doc in docs)
    destinations = check.named_destinations
    for doc, (page, _) in zip(docs, links):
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


def reading_source(folder, meta, out, pages):
    """Replace the proof inputs by a local guide with the full edition's numbering."""
    main = (folder / meta["source"]).read_text()
    if r"\supplements" not in main:
        return None
    bianchi = folder.name == "03-products"
    marker = r"\input{split-comparison.tex}" if bianchi else r"\supplements"
    start = main.index(marker)
    tail = r"\paragraph{AI assistance and review.}"
    end = main.index(tail, start)
    # Fail if the stretch to be replaced ever includes anything else.
    inputs = re.findall(r"\\input\{([^}]+)\}", main[start:end])
    if re.sub(r"\\input\{[^}]+\}|\\supplements", "", main[start:end]).strip():
        raise ValueError(f"Unrecognised material before the bibliography of {folder}")
    aux = (out / meta["pdf"]).with_suffix(".aux").read_text()
    labels = {key: (num, anchor) for key, num, anchor in
              re.findall(r"\\newlabel\{([^}]+)\}\{\{([^}]*)\}\{\d+\}\{.*\}\{([^{}]+)\}\{\}\}", aux)}
    guide = [r"""\Needspace{10\baselineskip}
\section*{Proofs in the complete edition}
\addcontentsline{toc}{section}{Proofs in the complete edition}
\noindent The links below open the complete collection. The printed
references count PDF pages from its cover, including the opening material.
\par\smallskip\begingroup\small"""]
    redirects = []
    for name in inputs:
        if not re.fullmatch(r"P\d+\.tex|split-comparison\.tex|bianchi-(marks|relations|points)\.tex", name):
            raise ValueError(f"Unexpected proof file {name}")
        chapter = (folder / name).read_text()
        title, key = re.findall(r"\\section\{([^{}]+)\}\s*\\label\{([^}]+)\}", chapter)[0]
        code, anchor = labels[key]
        page = pages[meta["number"] + "." + anchor]
        # In a remote PDF action the page index starts at zero.
        guide.append(r"""\par\smallskip\noindent\hypertarget{guide.%s}{}\textbf{%s}\enspace %s
\nobreak\hfill\mbox{\pdfstartlink attr{/Border [0 0 0]} user{
/Subtype /Link /A << /S /GoToR /F (%s) /D [%d /Fit] >>}
\textcolor{accent}{PDF p.~%d}\pdfendlink}\par""" %
                     (code, code, title, SERIES["pdf"], page, page+1))
        for label in re.findall(r"\\label\{([^}]+)\}", chapter):
            number, original = labels[label]
            redirects.append(r"\newlabel{%s}{{%s}{%d}{}{guide.%s}{}}" %
                             (label, number, pages[meta["number"] + "." + original]+1, code))
    guide.append(r"\endgroup")
    source = standalone(folder, meta)
    begin = (folder / inputs[0]).read_text() if bianchi else "\n\\supplements\n"
    cut = source.index(begin)
    source = source[:cut] + "\n".join(guide) + "\n\n" + source[source.index(tail, cut):]
    return source.replace(r"\begin{document}", "\n".join(redirects) + "\n" + r"\begin{document}", 1)


def reading_edition(out, pool, entries, files, intro, idx, series):
    """Reuse the complete build and reflow just the texts that have supplements."""
    from pypdf import PdfReader

    full = PdfReader(series)
    pages = {k: full.get_destination_page_number(v) for k, v in full.named_destinations.items()}
    sub = out / "main"
    sub.mkdir()
    sources = {d: reading_source(d, m, out, pages) for d, m in ARTICLES}

    def compile_text(i):
        d, m = ARTICLES[i]
        if sources[d] is None:
            return files[i]
        return article(d, m, sub, text=sources[d])

    texts = list(pool.map(compile_text, range(len(files))))
    first = sub / SERIES["volumes"][0]["pdf"]
    edition = sub / SERIES["main_edition"]
    bind(ARTICLES[:3], texts[:3], first, first=True, reading=True)
    bind(entries, [intro, idx, first, *texts[3:]], edition, reading=True)
    check = PdfReader(edition)
    targets = check.named_destinations
    external = set()
    for page in check.pages:
        for link in page.get("/Annots", []):
            action = link.get_object().get("/A", {})
            if action.get("/S") == "/GoToR":
                if action["/F"] != SERIES["pdf"]:
                    raise ValueError(f"Unexpected external file {action}")
                external.add(action["/D"][0])
            if action.get("/S") == "/GoTo" and isinstance(action["/D"], str):
                if action["/D"] not in targets:
                    raise ValueError(f"Broken internal link {action}")
    expected = {p for k, p in pages.items() if re.search(
        r"\.(?:section|appendix)\.supp\.\d+$|^I\.3\.appendix\.[E-H]$", k)}
    if external != expected or len(expected) != 18:
        raise ValueError(f"Wrong set of proof links {external} vs {expected}")
    print(f"Main edition, {len(check.pages)} pages and {len(external)} linked proofs")
    export_sources(out, sources)
    edition.replace(ROOT / edition.name)


def export_sources(out, overrides=None):
    """Make each article a single compilable file with only the labels it cites."""
    source_zip = out / SERIES["main_sources" if overrides else "source_bundle"]
    with zipfile.ZipFile(source_zip, "w") as archive:
        for folder, meta in ARTICLES + [(ROOT, OPENING), (ROOT, INDEX)]:
            source = (overrides or {}).get(folder) or standalone(folder, meta)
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
    args = parser.parse_args()
    if args.changes:
        changes()
        return
    check_order()
    if args.order:
        return
    with tempfile.TemporaryDirectory(dir=ROOT) as temp, ThreadPoolExecutor(5) as pool:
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
            first = out / SERIES["volumes"][0]["pdf"]
            bind(ARTICLES[:3], files[:3], first, first=True)
            questions = [
                "How can arithmetic information reconstruct a Hecke algebra?",
                "How does integral structure manifest itself geometrically?",
                "What can we recover about rational points and ranks?",
                "What laws govern arithmetic configurations as they grow?",
                "How much arithmetic can remain hidden from every rational component?",
            ]
            entries = [(ROOT, OPENING), (ROOT, INDEX)]
            for vol, question in zip(SERIES["volumes"], questions, strict=True):
                entries.append((ROOT, {"number": vol["number"], "short_title": vol["title"],
                                       "question": question}))
            bind(entries, [intro, idx, first, *files[3:]], series)
            reading_edition(out, pool, entries, files, intro, idx, series)
            if not same_article(ROOT / OPENING["pdf"], intro):
                intro.replace(ROOT / OPENING["pdf"])
            first.replace(ROOT / first.name)
            export_sources(out)
            if not same_article(ROOT / INDEX["pdf"], idx):
                idx.replace(ROOT / INDEX["pdf"])
            series.replace(ROOT / SERIES["pdf"])
        for src, (d, m) in zip(files, selected):
            if not same_article(d / m["pdf"], src):
                src.replace(d / m["pdf"])


if __name__ == "__main__":
    main()
