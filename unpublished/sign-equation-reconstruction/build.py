"""Build the individual papers and their linked reading copy."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import io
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
PAPERS = [m["number"] for _, m in ARTICLES]


def check_order():
    """Reject any citation of a later paper by label, title, or supplement."""
    labels = {}
    groups = {}
    texts = []
    for folder, meta in ARTICLES:
        number = meta["number"]
        main = (folder / meta["source"]).read_text()
        inputs = set(re.findall(r"\\input\{([^/{}]+\.tex)\}", main))
        if inputs != {p.name for p in folder.glob("*.tex") if p.name != meta["source"]}:
            raise ValueError(f"{number} has missing or unreferenced TeX files.")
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
        targets.update(re.findall(r"\bPaper[ ~]+(I{1,3}|IV|V)\b", source))
        targets.update(groups[k] for k in re.findall(r"\bP(\d+)\b", source)
                       if k in groups and number != groups[k])
        if not targets.issubset(PAPERS[:PAPERS.index(number)]):
            raise ValueError(f"Forward or self-reference in Paper {number} to {targets}")
        print(number, "uses", ", ".join(p for p in PAPERS if p in targets) or "no other paper")


def changes():
    """Compare the live monograph and topic inputs with this edition."""
    paths = ["unpublished/hecke-blocks", "research/arithmetic/HECKE*.md",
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
    needed.update(re.findall(r"\\xref\{([^}]+)\}", (ROOT / INDEX["source"]).read_text()))
    for key in sorted(needed):
        values = table.get(key, [])
        if len(values) != 1 or values[0].endswith("."):
            raise ValueError(f"Unresolved cross-reference {key} {values}")
        lines.append(r"\serieslabel{" + key + "}{" + values[0] + "}")
    return "\n".join(lines) + "\n"


def index(docs):
    from reportlab.lib.pagesizes import A4
    from reportlab.pdfgen.canvas import Canvas

    cover = io.BytesIO()
    c = Canvas(cover, pagesize=A4, invariant=1)
    w, h = A4

    def line(x, y, msg, font="Times-Roman", size=12, center=False):
        c.setFont(font, size)
        width = c.stringWidth(msg, font, size)
        if center:
            x = (w-width)/2
        if x + width > w - 52:
            raise ValueError(msg)
        c.drawString(x, y, msg)

    line(0, h-117, "Sign\u2013Equation Reconstruction", size=25, center=True)
    line(0, h-150, "Roy van Rijn", size=15, center=True)
    line(0, h-198, "Five papers on Hecke algebras and arithmetic", "Times-Italic", 14, True)
    line(71, h-257, "Contents", "Times-Bold", 17)
    line(w-108, h-257, "Page", "Times-Italic", 11)
    page = 1
    links = []
    for i, ((_, meta), doc) in enumerate(zip(ARTICLES, docs)):
        y = h - 300 - 68*i
        line(71, y, meta["number"], "Times-Bold", 13)
        line(108, y, meta["short_title"], "Times-Bold", 13)
        line(108, y-18, meta["question"], "Times-Italic", 11.5)
        c.setFont("Times-Roman", 12)
        c.drawRightString(w-80, y, str(page+1))
        links.append((page, (68, y-26, w-68, y+14)))
        page += len(doc.pages)
    line(71, 221, "Computational index", "Times-Bold", 13)
    c.setFont("Times-Roman", 12)
    c.drawRightString(w-80, 221, str(page+1))
    links.append((page, (68, 214, w-68, 235)))
    line(71, 177, "The example at 431", "Times-Bold", 13)
    for i, msg in enumerate([
        "Begin with the two elliptic curves in the introduction to I. For the integral",
        "comparison read I, Sections 4 and 5. For the two Selmer groups turn to IV,",
        "Section 2. Paper V returns to the same level to locate a missing differential."
    ]):
        line(71, 157-15*i, msg, size=11.8)
    line(0, 68, "The page numbers above refer to this collection. Each paper retains its own pagination.",
         "Times-Italic", 10.5, True)
    c.showPage()
    c.save()
    return cover, links


def bind(files, out):
    from pypdf import PdfReader, PdfWriter
    from pypdf.annotations import Link

    docs = [PdfReader(path) for path in files]
    cover, links = index(docs)
    writer = PdfWriter()
    writer.add_metadata({"/Title": SERIES["title"], "/Author": SERIES["author"]["name"]})
    writer.add_page(PdfReader(cover).pages[0])
    for (_, meta), doc, (page, rect) in zip(ARTICLES + [(ROOT, INDEX)], docs, links):
        print(meta["number"], len(doc.pages), "pages  ", meta["short_title"])
        writer.append(doc, outline_item=(meta["number"] + ". " if meta["number"] else "")
                      + meta["short_title"])
        writer.add_annotation(0, Link(rect=rect, target_page_index=page))
    writer.write(out)
    check = PdfReader(out)
    assert len(check.pages[0]["/Annots"]) == len(ARTICLES) + 1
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


def export_sources(out):
    """Make each article a single compilable file with only the labels it cites."""
    source_zip = out / "sources.zip"
    with zipfile.ZipFile(source_zip, "w") as archive:
        for folder, meta in ARTICLES + [(ROOT, INDEX)]:
            source = standalone(folder, meta)
            name = Path(meta["pdf"]).with_suffix(".tex").name
            item = zipfile.ZipInfo(name, (2026, 12, 22, 0, 0, 0))
            item.create_system = 3
            item.external_attr = 0o100644 << 16
            archive.writestr(item, source.encode(), compress_type=zipfile.ZIP_DEFLATED)
    source_zip.replace(ROOT / source_zip.name)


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
            series = out / SERIES["pdf"]
            bind(files + [idx], series)
            export_sources(out)
            idx.replace(ROOT / INDEX["pdf"])
            series.replace(ROOT / SERIES["pdf"])
        for src, (d, m) in zip(files, selected):
            src.replace(d / m["pdf"])


if __name__ == "__main__":
    main()
