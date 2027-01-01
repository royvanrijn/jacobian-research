"""Verify the double plane, conic intersections and all retained point witnesses in Sage."""

import json
from collections import Counter
from itertools import combinations
from math import gcd
from pathlib import Path

from sage.all import QQ, PolynomialRing, matrix, vector

from pair import intersections
from search import basis, cross, dot, ordinate, primitive, restricted


def records(name):
    return [json.loads(row) for row in Path(name).read_text().splitlines()]


def form(values, degree, variables):
    x, y, z = variables
    powers = [
        x ** (degree - i) * y ** (i - j) * z**j for i in range(degree + 1) for j in range(i + 1)
    ]
    assert len(powers) == len(values)
    return sum(QQ(a) * v for a, v in zip(values, powers))


def check_projection(plane):
    quartic = json.loads(Path("construction_inputs.json").read_text())["quartic"]["quartic"]
    R = PolynomialRing(QQ, "x,y,z")
    x, y, z = R.gens()
    M = matrix(QQ, plane["matrix"])
    assert M.det()
    a, b, c = M * vector(R, [x, y, z])
    P = PolynomialRing(R, "u")
    u = P.gen()
    F = sum(
        QQ(row["coefficient"]) * (u + a) ** i * u**j * b**k * c**m
        for row in quartic
        for i, j, k, m in [row["powers"]]
    )
    assert F.degree() == 2
    H, G, Q = F.list()
    assert Q.gcd(G).gcd(H).degree() == 0
    assert matrix(QQ, [[Q.derivative(v).derivative(w) for w in R.gens()] for v in R.gens()]).det()
    S = form(plane["form"], 6, R.gens())
    D = G**2 - 4 * Q * H
    scale = QQ(D.lc() / S.lc())
    assert scale.is_square() and D == scale * S
    node = plane["node"]
    I = R.ideal([S.derivative(v) for v in R.gens()])
    for v, n in zip(R.gens(), node):
        assert n
        assert (I + R.ideal(v - 1)) == R.ideal([t - QQ(k) / n for t, k in zip(R.gens(), node)])
    assert Q(*node) == G(*node) == H(*node) == 0
    print("PASS projection from quartic node, square scaling and unique reduced plane node")
    return S


def check_curves(plane, S):
    R = S.parent()
    lines = plane["lines"]
    assert len(lines) == len(set(map(tuple, lines))) == 23
    t = PolynomialRing(QQ, "t").gen()
    for line in lines:
        u, v = basis(tuple(line))
        f = S(*(a * t + b for a, b in zip(u, v)))
        assert f and f.is_square()
    qs = []
    for row in records("conics.jsonl"):
        q, g, h = [form(row[k], d, R.gens()) for k, d in [("q", 2), ("g", 3), ("h", 4)]]
        a, b, c, d, e, f = row["q"]
        assert 4 * a * d * f + b * c * e - a * e * e - d * c * c - f * b * b
        assert g * g + q * h == S
        qs.append(primitive(row["q"]))
    assert len(qs) == len(set(qs)) == 544
    pts = intersections(qs)
    node = tuple(plane["node"])
    assert Counter(pts.values()) == {1: 77980, 3: 15, 17391: 1}
    assert pts[node] == 187 * 186 // 2
    triples = sorted(p for p in pts if pts[p] == 3)
    assert triples == list(map(tuple, plane["crossings"]))
    assert all(dot(p, l) for p in triples for l in lines)
    pairs = {primitive(cross(a, b)) for a, b in combinations(triples, 2)}
    assert len(pairs) == 105 and all(dot(node, l) for l in pairs)
    print("PASS 23 split lines, 544 split conics, 77,996 rational intersections and 105 secants")
    return pairs


def check_points(plane, pairs):
    seen = set()
    rows = records("sections.jsonl")
    t = PolynomialRing(QQ, "t").gen()
    for row in rows:
        l = tuple(row["line"])
        assert primitive(l) == l and l not in seen and dot(l, plane["node"])
        seen.add(l)
        assert row["method"] == ("crossings" if l in pairs else "incidence")
        u, v = basis(l)
        assert (u, v) == (tuple(row["U"]), tuple(row["V"]))
        f = row["f"]
        assert restricted(plane["form"], u, v) == f
        poly = sum(a * t**i for i, a in enumerate(f))
        assert poly.degree() in (5, 6) and poly.is_squarefree()
        count = 0
        xs = set()
        for x, z in row["x"]:
            assert gcd(x, z) == 1 and (z > 0 or z == 0 and x == 1)
            assert (x, z) not in xs
            xs.add((x, z))
            count += 1 + bool(ordinate(f, x, z))
        assert count == row["count"]
    assert pairs <= seen and len(rows) == 130
    assert max(r["count"] for r in rows if r["method"] == "crossings") == 62
    top = [r for r in rows if r["count"] >= 94]
    assert len(top) == 2 and all(r["count"] == 94 for r in top)
    # Distinguish the two curves using a common prime of good reduction.
    for p in (41, 43, 47, 53, 59, 61, 67, 71, 73, 79):
        from sage.all import GF

        K = GF(p)
        fs = [PolynomialRing(K, "t")(r["f"]) for r in top]
        if all(f.degree() == 6 and f.is_squarefree() for f in fs):
            sizes = [
                sum(1 if not a else 2 * int(a.is_square()) for a in [f(x) for x in K] + [f[6]])
                for f in fs
            ]
            if sizes[0] != sizes[1]:
                break
    else:
        raise AssertionError("Need a distinguishing prime")
    print("PASS all 130 point lists and two leaders of 94. Good reduction at", p, "gives", sizes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    plane = json.loads(Path("plane.json").read_text())
    S = check_projection(plane)
    check_points(plane, check_curves(plane, S))
