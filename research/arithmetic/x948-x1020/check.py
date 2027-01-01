"""Verify the stored split curves and the point lower bounds over the rationals."""

from collections import Counter
from itertools import combinations
import json
from math import gcd

import sys
from sage.all import QQ, PolynomialRing, vector, matrix
from models import check_x948, check_x1020, here

sys.path.insert(1, str(here.parent / "x1092"))
from check_plane import form
from cross import crossings
from search import basis, cross, dot, ordinate, primitive, restricted, values
from pack import rows


def branch(f, g, a, c):
    assert c * c == a**3 + f * a + g
    assert (a.degree(), c.degree()) == (6, 9)
    R = PolynomialRing(QQ, "v,t,w")
    v, t, w = R.gens()
    U = v - (c // a)(t)
    D = U**4 - 6 * a(t) * U * U - 8 * c(t) * U - 3 * a(t) ** 2 - 4 * f(t)
    assert D.degree() == 6
    return D.homogenize(w)


def check_planes(data):
    forms = {}
    for name in ("x948", "x1020", "flip"):
        plane = data[name]
        if name != "flip":
            D = branch(*(check_x948() if name == "x948" else check_x1020()))
            M = matrix(QQ, plane["matrix"])
            assert M.det()
            D = D(*list(M * vector(D.parent().gens())))
        else:
            original = forms["x1020"]
            x, y, z = original.parent().gens()
            M = matrix(QQ, data["x1020"]["nodes"][3:]).transpose()
            assert M.det()
            T = M * vector([y * z, x * z, x * y])
            D, rem = original(*T).quo_rem((x * y * z) ** 2)
            assert not rem
            assert 2 * T[0] + T[1] == -152551 * x * y + 5967731 * x * z + 561 * y * z
        R = D.parent()
        S = form(plane["form"], 6, R.gens())
        scale = QQ(D.lc() / S.lc())
        assert scale and scale.is_square() and D == scale * S
        grad = [S.derivative(v) for v in R.gens()]
        assert len(plane["nodes"]) == (1 if name == "x948" else 6)
        for p in plane["nodes"]:
            assert any(p) and not S(*p) and all(not h(*p) for h in grad)
        forms[name] = S
        print("PASS square scaling and marked singularities on", name)
    return forms


def check_curves(name, plane, S, certificates):
    lines = list(map(tuple, plane["lines"]))
    assert len(lines) == len(set(lines)) == {"x948": 15, "x1020": 2, "flip": 1}[name]
    t = PolynomialRing(QQ, "t").gen()
    for line in lines:
        assert primitive(line) == line
        u, v = basis(line)
        f = S(*(a * t + b for a, b in zip(u, v)))
        assert f and f.is_square()

    qs = []
    for row in certificates:
        q, g, h = [form(row[k], d, S.parent().gens()) for k, d in [("q", 2), ("g", 3), ("h", 4)]]
        a, b, c, d, e, f = row["q"]
        assert 4 * a * d * f + b * c * e - a * e * e - d * c * c - f * b * b
        assert S == g * g + q * h
        assert g % q
        qs.append(primitive(row["q"]))
    assert len(qs) == len(set(qs)) == {"x948": 503, "x1020": 0, "flip": 1}[name]
    if name == "flip":
        assert qs == [(0, 152551, -5967731, 0, -561, 0)]
    print("PASS", name, len(lines), "square line restrictions and", len(qs), "split conics")
    if name != "x948":
        return set(), qs
    pts = crossings(qs)
    assert Counter(pts.values()) == {1: 69329, 3: 17, 25200: 1}
    node = tuple(plane["nodes"][0])
    assert pts[node] == 225 * 224 // 2
    triples = sorted(p for p, n in pts.items() if n == 3)
    assert triples == list(map(tuple, plane["crossings"]))
    assert all(sum(values(q, p) == 0 for q in qs) == 3 for p in triples)
    assert all(dot(p, l) for l in lines for p in triples)
    pairs = {primitive(cross(p, q)) for p, q in combinations(triples, 2)}
    assert len(pairs) == 136 and all(dot(node, l) for l in pairs)
    return pairs, qs


def check_sections(name, plane, S, certificates, pairs, qs):
    t = PolynomialRing(QQ, "x").gen()
    seen = set()
    for row in certificates:
        line = tuple(row["line"])
        assert primitive(line) == line and line not in seen
        assert all(dot(p, line) for p in plane["nodes"])
        seen.add(line)
        assert (line in pairs) == (row["method"] == "crossings")
        u, v = basis(line)
        assert u == tuple(row["U"]) and v == tuple(row["V"])
        f = row["f"]
        assert f == restricted(plane["form"], u, v)
        poly = S(*(a * t + b for a, b in zip(u, v)))
        assert poly == sum(a * t**i for i, a in enumerate(f))
        assert poly.degree() in (5, 6) and poly.is_squarefree()
        count = 0
        xs = set()
        for x, z in row["x"]:
            assert gcd(x, z) == 1 and (z > 0 or z == 0 and x == 1)
            assert (x, z) not in xs
            xs.add((x, z))
            count += 1 + bool(ordinate(f, x, z))
        assert count == row["count"]
        if name == "x948" and count == 50:
            assert line == (27, 14329, 253703)
            pts = [tuple(i * x + j * z for i, j in zip(u, v)) for x, z in xs]
            incidences = Counter(
                (sum(not dot(p, l) for l in plane["lines"]), sum(not values(q, p) for q in qs))
                for p in pts
            )
            assert incidences == {(1, 0): 15, (0, 1): 8, (0, 3): 2}
    assert pairs <= seen
    assert len(seen) == {"x948": 310, "x1020": 32, "flip": 64}[name]
    best = max(row["count"] for row in certificates)
    assert best == (50 if name == "x948" else 8)
    if name == "x948":
        assert sum(row["count"] == 50 for row in certificates) == 1
    print("PASS", name, len(seen), "smooth sections, best certified count", best)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    data = json.loads((here / "planes.json").read_text())
    forms = check_planes(data)
    conics = list(rows(here / "conics.jsonl"))
    sections = list(rows(here / "sections.jsonl"))
    assert len(conics) == 504 and len(sections) == 406
    for name, S in forms.items():
        pairs, qs = check_curves(name, data[name], S, [r for r in conics if r["plane"] == name])
        check_sections(name, data[name], S, [r for r in sections if r["plane"] == name], pairs, qs)
