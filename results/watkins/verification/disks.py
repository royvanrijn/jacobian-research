"""Replay the elliptic points in the trace disk calculation (Section 6).

The polynomial tests are specific to these cubics. Root numbers supply a
consistency check only. They are never used to assign a Weil extension.
"""

import argparse
import json
import re
import subprocess
from pathlib import Path

from verify import HERE, batch_records, label, records, require


MODELS = [(0, 1), (-1, 1), (0, 4), (2, 1), (1, -1), (-4, 4)]


def local_image(a, b):
    """Image at 2 on the roots of x^3 + ax + b for these twelve models."""
    disc = -4 * a**3 - 27 * b**2
    if disc % 2:
        # Simple reduction, so Frobenius permutes the lifts as the roots mod 2.
        roots = sum((x**3 + a * x + b) % 2 == 0 for x in (0, 1))
        return {1: "U", 0: "C_3"}[roots]
    # The single Newton slope gives root valuation 2/3. The discriminant
    # class distinguishes S3 from A3 without approximating any roots.
    require(a % 4 == 0 and b % 8 == 4, (a, b))
    require(disc % 16 == 0 and (disc // 16) % 8 in (3, 5, 7), disc)
    return "S_3"


def read_rows(live, cache):
    data = json.loads((HERE / "disks.json").read_text())
    rows = batch_records(data, 1, 12, False, 2 if live else None)
    all_rows = {}
    for stem in ("selected", "extrapolation", "pairs", "differences"):
        obj = json.loads((HERE / (stem + ".json")).read_text())
        for batch in obj if isinstance(obj, list) else [obj]:
            for row in batch["data"]:
                require(all_rows.setdefault(label(row), row) == row, label(row))
    require(len(all_rows) == 629, "original sample")
    for row in rows:
        require(all_rows.setdefault(label(row), row) == row, label(row))
    require(len(all_rows) == 638, "union with disk examples")
    extra = json.loads((HERE / "fields.json").read_text())
    row, = batch_records(extra, 1, 1, False, None)
    all_rows[label(row)] = row
    require(len(all_rows) == 639, "union with marked cubic example")
    split = json.loads((HERE / "quaternion.json").read_text())
    for row in batch_records(split, 1, 24, False, None):
        require(all_rows.setdefault(label(row), row) == row, label(row))
    require(len(all_rows) == 659, "union with split quaternionic examples")
    branches = json.loads((HERE / "branches.json").read_text())
    for row in batch_records(branches, 10, 58, False, None):
        require(all_rows.setdefault(label(row), row) == row, label(row))
    require(len(all_rows) == 717, "union with fixed branch examples")
    nonsquarefree = json.loads((HERE / "nonsquarefree.json").read_text())
    for row in batch_records(nonsquarefree, 1, 8, False, None):
        require(all_rows.setdefault(label(row), row) == row, label(row))
    require(len(all_rows) == 725, "union with nonsquarefree examples")
    if cache is not None:
        cache.mkdir(exist_ok=True, parents=True)
        pinned = {label(r): r for r in records(cache) if label(r) in all_rows}
        require(pinned == all_rows, "comparison of 725 labels with Cremona data")
    return {tuple(row["ainvs"]): row for row in rows}


def compute():
    # The GP input consists solely of the explicit integer models above.
    script = ""
    for a, b in MODELS:
        script += f"E=ellinit([{a},{b}]);F=elltwist(E,5);\n"
        for curve in ("E", "F"):
            script += (
                f"M=ellminimalmodel({curve});"
                "print([M[1..5],ellglobalred(M)[1],elllocalred(M,2)[1],ellrootno(M,2)])\n"
            )
    p = subprocess.run(["gp", "-fq"], input=script, capture_output=True, text=True, check=True)
    require("***" not in p.stderr, p.stderr)
    results = [json.loads(line) for line in p.stdout.splitlines()]
    require(len(results) == 2 * len(MODELS), "GP record count")
    return results


def table(rows):
    results = compute()
    lines = []
    for i, (a, b) in enumerate(MODELS):
        n = 2 if i < 3 else 3
        image = ("U", "C_3", "S_3")[i % 3]
        names, signs = [], []
        for j, t in enumerate((1, 5)):
            coeffs, conductor, exponent, sign = results[2 * i + j]
            require(coeffs == [0, 0, 0, a * t**2, b * t**3], coeffs)
            require(local_image(*coeffs[3:]) == image, coeffs)
            row = rows.pop(tuple(coeffs))
            require((conductor, exponent) == (row["conductor"], n), row)
            parts = re.fullmatch(r"(\d+)\.([a-z]+)(\d+)", label(row))
            names.append(r"\curve{{{}}}{{{}}}{{{}}}".format(*parts.groups()))
            signs.append(sign)
        require(signs[0] in (-1, 1) and signs[1] == (-1)**n * signs[0], names)
        pair = ",".join("+" if x == 1 else "-" for x in signs)
        cells = ["$%d$" % n, "$%s$" % image, f"$({a},{b})$", *names, f"$({pair})$"]
        lines.append(" & ".join(cells) + r" \\")
    require(not rows, "unused LMFDB record")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true", help="repeat the 12-label LMFDB query")
    parser.add_argument("--ecdata", type=Path, help="check the union against the pinned data")
    parser.add_argument("--write", action="store_true", help="regenerate the table")
    args = parser.parse_args()
    output = table(read_rows(args.live, args.ecdata))
    dest = HERE / "disks.tex"
    if args.write:
        dest.write_text(output)
    require(dest.read_text() == output, "Section 6 table mismatch")
    print(output, end="")
