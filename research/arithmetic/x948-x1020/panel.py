"""Form secants, supplying both known lifts to the shared genus-two search."""

from itertools import combinations
from math import isqrt
from pathlib import Path
from multiprocessing import Pool
import sys, os, json
import search
from search import cross, dot, primitive, restricted, lines, xpair, ordinate
from verify import smooth_mod, trim


def rational_points(nodes, form, special):
    for u, v in combinations(nodes, 2):
        line = primitive(cross(u, v))
        if line in special:
            continue
        f = restricted(form, u, v)
        assert f[:2] == f[-2:] == [0, 0]
        C, B, A = f[2:5]
        if B * B == 4 * A * C:
            continue
        for i, j in [(1, 0), (0, 1)] + [(-dot(s, v), dot(s, u)) for s in special]:
            W = A * i * i + B * i * j + C * j * j
            if W >= 0 and isqrt(W) ** 2 == W:
                break
        else:
            continue
        w = isqrt(W)
        k, h = (1, 0) if j else (0, 1)
        a = A * k * k + B * k * h + C * h * h
        b = 2 * A * i * k + B * (i * h + j * k) + 2 * C * h * j
        scale = isqrt(abs(a)) or 1
        found = set()
        for m in range(-9, 10):
            slope = m * scale
            r, s = 2 * w * slope - b, a - slope * slope
            x, z = i * s + k * r, j * s + h * r
            if x * z == 0:
                continue
            ordinate(f, x, z)
            point = primitive(tuple(p * x + q * z for p, q in zip(u, v)))
            if point not in found and all(dot(point, l) for l in special):
                yield point
                found.add(point)


def make_panel():
    seeds = {}
    methods = {}

    def add(l, m, pts=()):
        if l not in search.special and all(dot(l, p) for p in nodes):
            methods[l] = m
            seeds.setdefault(l, set()).update(pts)

    def join(points, method):
        for x, y in combinations(sorted(set(points)), 2):
            add(primitive(cross(x, y)), method, [x, y])

    nodes = lines("nodes")
    if len(nodes) == 1:
        join([p for p in lines("points") if max(map(abs, p)) <= 4500], "small")
        for s, _, *l in lines("offlines"):
            add(primitive(l), "incidence")
        for line in lines("rich"):
            add(line, "mixed")
        join([p[:3] for p in lines("allpts") if p[3] == 3], "crossings")
    else:
        points = list(rational_points(nodes, search.form, search.special))
        print(len(points), "parametrized points", file=sys.stderr)
        join(points, "residual")
        if search.conics:
            # q = b*xy+c*xz+e*yz, use x=1, y=m.
            ((a, b, c, d, e, f),) = search.conics
            assert a == d == f == 0
            for m in range(1, 33):
                p = primitive((c + e * m, m * (c + e * m), -b * m))
                for v in points:
                    l = cross(p, v)
                    if any(l):
                        add(primitive(l), "conic", [p, v])
    return seeds, methods


def geometric(u, v):
    pts = original(u, v)
    line = primitive(cross(u, v))
    i = next(i for i, t in enumerate(line) if t)
    for p in seeds[line]:
        pts.add(xpair(cross(p, v)[i], cross(u, p)[i]))
    return pts


def run(item):
    l, method, bound = item
    try:
        return search.try_line(item)
    except Exception:
        print("error on", l, file=sys.stderr)
        raise


if __name__ == "__main__":
    search.bindir = Path(sys.argv[1]).resolve()
    search.form = lines("form")[0]
    search.special = lines("special")
    search.conics = lines("qf")
    search.smooth_mod = lambda f, p: len(f) >= 6 and smooth_mod(f, p)
    search.trim = trim
    original = search.geometric
    search.geometric = geometric
    os.environ["CUBIC_OLD"] = "1"
    seeds, methods = make_panel()
    if len(sys.argv) > 4:
        methods = {
            tuple(row["line"]): row["method"]
            for row in map(json.loads, Path(sys.argv[4]).read_text().splitlines())
        }
    print(len(methods), "candidate lines", file=sys.stderr)
    items = [(l, methods[l], int(sys.argv[3])) for l in sorted(methods)]
    with Pool(int(sys.argv[2])) as pool:
        for r in pool.imap(run, items, chunksize=8 if len(items) > 500 else 1):
            print(json.dumps(r, separators=(",", ":")), flush=True)
