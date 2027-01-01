"""Preselect triple-to-pair joins by square discriminants on six conics."""

import sys
from multiprocessing import Pool
from search import cross, primitive, lines
from math import isqrt


def dual(q):
    a, b, c, d, e, f = q
    return (
        e * e - 4 * d * f,
        4 * b * f - 2 * c * e,
        4 * c * d - 2 * b * e,
        c * c - 4 * a * f,
        4 * a * e - 2 * b * c,
        b * b - 4 * a * d,
    )


def rich(line):
    i, j, k = line
    x, y, z, u, v, w = i * i, i * j, i * k, j * j, j * k, k * k
    n = 0
    for a, b, c, d, e, f in forms:
        t = a * x + b * y + c * z + d * u + e * v + f * w
        if t >= 0 and isqrt(t) ** 2 == t:
            n += 1
            if n == 6:
                return True
    return False


def batch(points):
    out = []
    for p in points:
        for t in triples:
            l = cross(p, t)
            if l[0] and rich(l):
                out.append(primitive(l))
    return out


if __name__ == "__main__":
    forms = list(map(dual, lines("qf")))
    points = lines("allpts")
    pairs = [p[:3] for p in points if p[3] == 1]
    triples = [p[:3] for p in points if p[3] == 3]
    assert lines("nodes") == [(1, 0, 0)]
    with Pool(int(sys.argv[1])) as pool:
        selected = set()
        for b in pool.imap_unordered(
            batch, (pairs[i : i + 100] for i in range(0, len(pairs), 100))
        ):
            selected.update(b)
    for l in sorted(selected):
        print(*l)
