"""Replay the split quaternionic table. A surviving line is only a necessary condition."""

import argparse
import json
import re
from collections import defaultdict
from pathlib import Path

from verify import (
    HERE, attach, batch_records, check_image_and_allen, gp, invariants, label, require,
)


def hilbert_table():
    """Compute the additive Hilbert pairing without the explicit symbol formula."""
    reps = (1, 3, 5, 7, 2, 6, 10, 14)
    squares = {i*i % 32 for i in range(32)}
    # The parity of a coordinate is the parity of its square. At any primitive
    # zero one partial derivative has valuation at most 2, so precision 5 lifts.
    primitive = [(x, y, z) for x in squares for y in squares for z in squares
                 if (x | y | z) & 1]
    pairing = {(a, b): int(not any((a*x + b*y - z) % 32 == 0 for x, y, z in primitive))
               for a in reps for b in reps}
    values = {a: tuple(pairing[a, g] for g in (7, 5, 2)) for a in reps}
    require(len(set(values.values())) == 8, "eight distinct characters")
    require([values[g] for g in (7, 2, 5)] == [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
            "dual characters at B, C, F")
    for (a, b), symbol in pairing.items():
        i, j, k = values[a]
        u, v, w = values[b]
        require(symbol == (i*u + j*w + k*v) % 2, ("cup product", a, b))
    return pairing, values


def twist_class(ainvs):
    """Square class in (Tw) from the three-division resolvent alone."""
    delta, c4, *_ = invariants(ainvs)
    v = (delta & -delta).bit_length() - 1
    require(v >= 0 and v % 3 == 0, ("no dyadic cube root", ainvs))
    # Multiply the quadratic form by 12^2. The arguments become
    # 12*cuberoot(delta), -c4. Cubing fixes every odd residue mod 8.
    x = 12 * (delta >> v) * 2**(v // 3)
    y = -c4
    while (x | y) % 2 == 0:
        x //= 2
        y //= 2
    unit = -3*(x*x - x*y + y*y) % 8
    require(unit in (3, 7), ("ramified unit", ainvs, unit))
    return unit


def twist_table(full):
    """Count both quadratic characters at every quaternionic conductor."""
    counts = defaultdict(int)
    for row in full:
        if (row["G"], row["e"]) == ("6", "8"):
            n = int(row["n"])
            require(n in (5, 6, 8), ("quaternionic conductor", n))
            unit = twist_class(json.loads(row["ainvs"]))
            counts[n, unit] += 1
    lines = []
    for n in (5, 6, 8):
        i, j = counts[n, 7], counts[n, 3]
        lines.append(f"{n} & {i} & {j} & {i+j}" + r" \\")
    return "\n".join(lines) + "\n"


def test_tangent(ainvs, pairing, values):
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
    require(twist_class(ainvs) == z, ("three-division twist versus isolated root", ainvs))
    require(units == [h, (2-h) % 8, (1-2*h) % 8], (ainvs, units))
    # (2,u)_2 for odd u is negative precisely for 3 and 5 modulo eight.
    chars = tuple(sorted(int(u in (3, 5)) for u in units[:2]))
    require((chars[0] != chars[1]) == (z == 3), (ainvs, z))
    # Enumerate the kernel in (Q3) directly from norm tests, before using
    # the explicit prediction. These binary linear equations extend to k.
    a, b = [2*u for u in units[:2]]
    require(values[a][1] == values[b][1] == 1, "odd valuations at C")
    require(tuple(sorted([values[a][2], values[b][2]])) == chars, "Frobenius at 2")
    lines = {v for t, v in values.items() if t != 1 and v[0] == 0
             and pairing[a, t] == pairing[b, t] == 0}
    expected = set() if z == 3 else {(0, 1, chars[0])}
    require(lines == expected, (ainvs, "scalar candidates", lines, expected))
    return z, chars


def table(rows):
    pairing, values = hilbert_table()
    groups = defaultdict(list)
    for x in attach(rows, gp(rows)):
        check_image_and_allen(x)
        require((x["G"], x["e"], x["g"]) == (6, 8, 1) and x["n"] in (5, 6), x)
        require(x["v"] >= x["bound"] >= x["s"] >= x["rank"], x)
        groups[x["n"], *test_tangent(x["ainvs"], pairing, values)].append(x)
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
    parser.add_argument("--write", action="store_true",
                        help="regenerate the split table and, with --rows, the twist counts")
    parser.add_argument("--rows", type=Path,
                        help="check completeness against verify.py --rows CSV and compare the twist counts")
    args = parser.parse_args()
    obj = json.loads((HERE / "quaternion.json").read_text())
    rows = batch_records(obj, 1, 24, False, 2 if args.live else None)
    if args.rows:
        import csv
        with args.rows.open(newline="") as stream:
            full = list(csv.DictReader(stream))
        require(len(full) == 199530, "full population required")
        require(len(set(map(label, full))) == len(full), "unique population labels")
        found = [x for x in full if (x["G"], x["g"], x["e"]) == ("6", "1", "8")
                 and x["n"] in ("5", "6")]
        require(sorted(map(label, found)) == sorted(map(label, rows)), "split quaternionic coverage")
        twists = twist_table(full)
        path = HERE / "selftwist.tex"
        if args.write:
            path.write_text(twists)
        require(path.read_text() == twists, "ramified self-twist counts")
        print("Population comparison passed")
        print(twists, end="")
    text = table(rows)
    path = HERE / "quaternion.tex"
    if args.write:
        path.write_text(text)
    require(path.read_text() == text, "split quaternionic table")
    print("24 self-twists, 72 Hensel disks, 64 Hilbert symbols and scalar constraints passed")


if __name__ == "__main__":
    main()
