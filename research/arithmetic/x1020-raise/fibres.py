"""Verify the frozen multi-cover cohort and write a size comparison to stdout."""

import csv
import json
import sys
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "x1020-search"))
from icarm import FIELDS, board_entry, display, fibre, measure, pari
from verify import certificate

change = pari("E->{my(v,F=ellminimalmodel(E,&v));v}")
combine = pari("(F,P,w)->{my(R=[0]);for(i=1,#w,if(w[i],R=elladd(F,R,ellmul(F,P[i],w[i]))));R}")


def integral(row, A, B):
    data = row["integral"]
    E = pari.ellinit([A, B])
    F = pari.ellminimalmodel(E)
    a, b, c, d, e = map(int, F[:5])
    if data["ainvs"] != [a, b, c, d, e]:
        raise ArithmeticError("minimal model")
    xs = data["x"]
    if len(set(xs)) != len(xs):
        raise ArithmeticError("duplicate integral pair")
    for x in xs:
        h = (a * x + c) ** 2 + 4 * (x**3 + b * x * x + d * x + e)
        if h <= 0 or isqrt(h) ** 2 != h or (isqrt(h) - a * x - c) % 2:
            raise ArithmeticError("integral lift")
    v = change(E)
    P = pari.ellchangepoint([[pari(x), pari(y)] for x, y in row["points"]], v)
    words = data["words"]
    if len(words) != 28 or any(len(w) != 28 for w in words):
        raise ArithmeticError("basis dimensions")
    matrix = pari.matrix(28, 28, [i for w in words for i in w])
    if abs(matrix.matdet()) != 1:
        raise ArithmeticError("subgroup index")
    back = []
    for w in words:
        R = combine(F, P, w)
        if (
            len(R) != 2
            or any(t.denominator() != 1 for t in R)
            or int(R[0]) not in xs
            or not F.ellisoncurve(R)
        ):
            raise ArithmeticError("integral basis point")
        back.append(tuple(Fraction(str(t)) for t in pari.ellchangepointinv(R, v)))
    certificate(A, B, back)
    print(
        row["r"],
        2 * len(xs),
        "integral points, change determinant",
        matrix.matdet(),
        file=sys.stderr,
    )


def check(row):
    a, b = row["r"]
    A, B = fibre(a, b)
    ps = [tuple(map(Fraction, p)) for p in row["points"]]
    if not 4 * A**3 + 27 * B**2 or not all(y * y == x**3 + A * x + B for x, y in ps):
        raise ArithmeticError("specialization")
    certificate(A, B, ps)
    if len(ps) == 28:
        integral(row, A, B)
    bad = row.get("bad", [])
    key, values = measure((a, b), [p for p, _, _ in bad])
    sign = None
    if bad:
        E = pari.ellminimalmodel(pari.ellinit([A, B]))
        if (
            len({int(p) for p, _, _ in bad}) != len(bad)
            or prod(int(p) ** v for p, v, _ in bad) != values[1]
        ):
            raise ArithmeticError("factorization")
        if not all(v > 0 and E.ellrootno(int(p)) == s for p, v, s in bad):
            raise ArithmeticError("local signs")
        sign = -prod(s for _, _, s in bad)
    return len(ps), key, values, sign


def comparison(db, rank, key, values):
    group = [r for r in db if r[1] >= rank]
    if any(v[2] == key for v in db):
        raise ArithmeticError("matching ICARM entry")
    return [
        1 + sum(r[3][i] is not None and r[3][i] < x for r in group) if x else None
        for i, x in enumerate(values)
    ]


def cohort(db, rank):
    group = [r for r in db if r[1] >= rank]
    winners = []
    for i in range(4):
        x = min((r for r in group if r[3][i] is not None), key=lambda r: r[3][i])
        winners.append([x[0], x[3][i]])
    return [len(group), winners]


def main():
    data = json.loads((HERE / "fibres.json").read_text())
    db = None
    if len(sys.argv) > 1:
        raw = Path(sys.argv[1]).read_bytes()
        if sha256(raw).hexdigest() != data["database_sha256"]:
            raise ValueError("use the documented ICARM snapshot")
        db = [board_entry(x) for x in json.loads(raw)["curves"]]
        for k, entry in data["cohorts"].items():
            if cohort(db, int(k)) != entry:
                raise ArithmeticError("comparison cohort")
    output = csv.writer(sys.stdout, lineterminator="\n")
    output.writerow(
        [
            "numerator",
            "denominator",
            "rank_at_least",
            "root_number",
            *FIELDS,
            "cohort",
            *["place_" + f for f in FIELDS],
        ]
    )
    counts = Counter()
    keys = set()
    for row in data["rows"]:
        rank, key, vals, sign = check(row)
        counts[rank] += 1
        keys.add(key)
        if db and comparison(db, rank, key, vals) != row["places"]:
            raise ArithmeticError("placement")
        size, minima = data["cohorts"][str(rank)]
        if any(x is not None and x <= minima[i][1] for i, x in enumerate(vals)):
            raise ArithmeticError("check record")
        output.writerow(
            [
                *row["r"],
                rank,
                sign,
                *[display(i, x) for i, x in enumerate(vals)],
                size,
                *row["places"],
            ]
        )
    if counts != {28: 2, 27: 11, 26: 31, 25: 83} or len(keys) != 127:
        raise ArithmeticError("cohort")
    print(counts, file=sys.stderr)


if __name__ == "__main__":
    main()
