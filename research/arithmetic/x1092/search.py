"""Search sections with geometric seeds and exact cubic interpolation."""

import json
import os
import re
import subprocess
import sys
import tempfile
from itertools import combinations
from math import gcd, isqrt
from multiprocessing import Pool
from pathlib import Path


def dot(a, b):
    return sum(i * j for i, j in zip(a, b))


def cross(a, b):
    return tuple(a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3))


def primitive(a):
    d = gcd(*a)
    if next(u for u in a if u) < 0:
        d = -d
    return tuple(u // d for u in a)


def basis(line):
    a, b, c = line
    g = gcd(a, b)
    if not g:
        return (1, 0, 0), (0, 1, 0)
    x = pow(a // g, -1, abs(b // g)) if b else a // g
    y = (g - x * a) // b if b else 0
    u, v = (b // g, -a // g, 0), (-c * x, -c * y, g)
    while True:
        if dot(v, v) < dot(u, u):
            u, v = v, u
        m, n = dot(u, v), dot(u, u)
        if 2 * abs(m) <= n:
            break
        q = (m + n // 2) // n
        v = tuple(i - q * j for i, j in zip(v, u))
    assert primitive(cross(u, v)) == line
    return u, v


def restricted(form, u, v):
    f = [0] * 7
    for h, (i0, i1, i2) in zip(form, [(6 - i, i - j, j) for i in range(7) for j in range(i + 1)]):
        p = [h]
        for n, r in enumerate([i0, i1, i2]):
            for _ in range(r):
                p = [v[n] * a + u[n] * b for a, b in zip(p + [0], [0] + p)]
        f = [a + b for a, b in zip(f, p)]
    return f


def xpair(x, z):
    d = gcd(x, z)
    if (z or x) < 0:
        d = -d
    return x // d, z // d


def values(q, x):
    a, b, c, d, e, f = q
    i, j, k = x
    return (a * i + b * j + c * k) * i + (d * j + e * k) * j + f * k * k


def geometric(u, v):
    pts = set()
    for l in special:
        pts.add(xpair(-dot(l, v), dot(l, u)))
    w = tuple(a + b for a, b in zip(u, v))
    for q in conics:
        a, c = values(q, u), values(q, v)
        b = values(q, w) - a - c
        if not a:
            pts.add((1, 0))
            if b:
                pts.add(xpair(-c, b))
            continue
        d = b * b - 4 * a * c
        if d < 0:
            continue
        s = isqrt(d)
        if s * s == d:
            pts.add(xpair(-b + s, 2 * a))
            pts.add(xpair(-b - s, 2 * a))
    return pts


def ordinate(f, x, z):
    n = sum(a * x**i * z ** (6 - i) for i, a in enumerate(f))
    y = isqrt(n)
    assert y * y == n
    return y


def parse(out, f):
    for line in out.splitlines():
        x, y, z = map(int, re.findall(r"-?\d+", line.split("#")[0]))
        assert ordinate(f, x, z) == abs(y)
        yield xpair(x, z)


def try_line(item):
    l, method, bound = item
    u, v = basis(l)
    f = restricted(form, u, v)
    if not any(
        smooth_mod(trim(f[:]), p)
        for p in (101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157)
    ):
        return {"line": l, "method": method, "count": 0}
    equation = " ".join(map(str, f))

    def run(*cmd):
        return subprocess.run(cmd, text=True, capture_output=True, check=True)

    xs = geometric(u, v)
    n = len(xs)
    more = run(bindir / "g2rp", equation, str(bound), "-t", "1")
    xs.update(parse(more.stdout, f))
    before = len(xs)
    with tempfile.NamedTemporaryFile(mode="w") as stream:
        for x, z in sorted(xs):
            print(x, ordinate(f, x, z), z, file=stream)
        stream.flush()
        result = run(bindir / "cubic", equation, stream.name, "-t", "1", "-maxpass", "30")
        assert "warning:" not in result.stderr
        xs.update(parse(result.stdout, f))
    count = sum(1 + bool(ordinate(f, x, z)) for x, z in xs)
    return {
        "line": l,
        "method": method,
        "U": u,
        "V": v,
        "f": f,
        "x": sorted(xs),
        "count": count,
        "geometry": n,
        "seeds": before,
    }


def lines(path):
    return [tuple(map(int, l.split())) for l in Path(path).read_text().splitlines()]


def panel():
    d = {}
    for s, _, a, b, c in lines("offlines"):
        l = primitive((a, b, c))
        if dot(node, l):
            d[l] = "incidence"
    triple = [p[:3] for p in lines("pairf") if p[:3] != node]
    for x, y in combinations(triple, 2):
        l = primitive(cross(x, y))
        if dot(node, l) and l not in special:
            d[l] = "crossings"
    return d


if __name__ == "__main__":
    from verify import smooth_mod, trim

    bindir = Path(sys.argv[1]).resolve()
    form = lines("form")[0]
    special = lines("special")
    conics = lines("qf")
    node = lines("nodes")[0]
    pool = panel()
    if len(sys.argv) > 4:
        pool = {
            tuple(r["line"]): r["method"]
            for r in map(json.loads, Path(sys.argv[4]).read_text().splitlines())
        }
    os.environ["CUBIC_OLD"] = "1"
    items = [(l, s, int(sys.argv[3])) for l, s in pool.items()]
    with Pool(int(sys.argv[2])) as workers:
        for row in workers.imap(try_line, items, chunksize=8 if len(items) > 500 else 1):
            print(json.dumps(row, separators=(",", ":")), flush=True)
