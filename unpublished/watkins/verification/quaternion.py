"""Replay the split quaternionic table. A surviving line is only a necessary condition."""

import argparse
import json
import re
from collections import defaultdict
from pathlib import Path

from verify import (
    HERE, attach, batch_records, check_image_and_allen, gp, invariants, label, require,
)


def test_tangent(ainvs):
    """Use f'(root) for the three square classes, independently checking (L)."""
    _, _, _, b2, b4, b6 = invariants(ainvs)

    def f(x):
        return ((x + b2)*x + 8*b4)*x + 16*b6

    def df(x):
        return (3*x + 2*b2)*x + 8*b4

    def power(x):
        return x & -x

    # Hensel gives one root congruent to x mod 1024 if v(f(x)) >= 10+v(f'(x))
    # and v(f'(x)) < 10. Three distinct disks exhaust this cubic.
    roots = []
    for x in range(1024):
        t = power(df(x))
        if 0 < t < 1024 and f(x) % (1024*t) == 0:
            require(8*t <= 1024, "precision of derivative unit")
            roots.append(x)
    require(len(roots) == 3, (ainvs, roots))
    # The isolated root has smaller derivative valuation than the close pair.
    r, p, q = sorted(roots, key=lambda x: power(df(x)))
    a = power(r-p)
    require(power(r-q) == a and power(q-p) == 2*a and 16*a <= 1024, roots)
    require([power(df(x)) for x in (p, q, r)] == [2*a*a, 2*a*a, a*a], roots)
    h = ((q-p)//(2*a) * ((r-p)//a)) % 8
    units = [df(x)//power(df(x)) % 8 for x in (p, q, r)]
    z = units[2]
    require(units == [h, (2-h) % 8, (1-2*h) % 8], (ainvs, units))
    # (2,u)_2 for odd u is negative precisely for 3 and 5 modulo eight.
    chars = tuple(sorted(int(u in (3, 5)) for u in units[:2]))
    require((chars[0] != chars[1]) == (z == 3), (ainvs, z))
    return z, chars


def table(rows):
    groups = defaultdict(list)
    for x in attach(rows, gp(rows)):
        check_image_and_allen(x)
        require((x["G"], x["e"], x["g"]) == (6, 8, 1) and x["n"] in (5, 6), x)
        require(x["v"] >= x["bound"] >= x["s"] >= x["rank"], x)
        groups[x["n"], *test_tangent(x["ainvs"])].append(x)
    lines = []
    for (n, z, (i, j)), xs in sorted(groups.items()):
        ex = min(xs, key=lambda x: (x["degree"], label(x)))
        curve = r"\curve{{{}}}{{{}}}{{{}}}".format(*re.fullmatch(r"(\d+)\.([a-z]+)(\d+)", label(ex)).groups())
        line = "--" if i != j else rf"\((0,1,{i})\)"
        cells = [n, z, rf"\(({i},{j})\)", line, len(xs), curve, ex["s"], ex["degree"], ex["v"]]
        lines.append(" & ".join(map(str, cells)) + r" \\")
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true", help="repeat the 24-label LMFDB query")
    parser.add_argument("--write", action="store_true", help="regenerate the table")
    parser.add_argument("--rows", type=Path, help="check completeness against verify.py --rows CSV")
    args = parser.parse_args()
    obj = json.loads((HERE / "quaternion.json").read_text())
    rows = batch_records(obj, 1, 24, False, 2 if args.live else None)
    if args.rows:
        import csv
        with args.rows.open(newline="") as stream:
            full = list(csv.DictReader(stream))
        require(len(full) == 199530, "full population required")
        found = [x for x in full if (x["g"], x["e"]) == ("1", "8") and x["n"] in ("5", "6")]
        require(sorted(map(label, found)) == sorted(map(label, rows)), "split quaternionic coverage")
        print("Population comparison passed")
    text = table(rows)
    path = HERE / "quaternion.tex"
    if args.write:
        path.write_text(text)
    require(path.read_text() == text, "split quaternionic table")
    print("24 curves, 72 Hensel disks, square classes and scalar constraints passed")


if __name__ == "__main__":
    main()
