"""One unit at mixed sevens. CPython 3.12 and g++ 13.3. All charges are doubled."""

from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from check_kempe_continuation import marked_sides
from check_kempe_isolated import isolated
from check_kempe_paths import degrees
from check_kempe_sectors import Corner, corners, edge_cost, least, triangle
from check_kempe_transfer import checker
from check_kempe_triangle import single
from check_kempe_upper import upper


def cycles():
    # 1 indicates a triangular edge from i to i+1. X denotes C or D.
    # M denotes a mixed vertex not selected for a reduced restoration.
    # R and S have q=3 with the isolated high outside A.
    counts = Counter()
    for e in product((0, 1), repeat=5):
        allowed = []
        for i in range(5):
            n = e[i - 1] + e[i]
            allowed.append(("AJM", "MRS", "X")[n])
        for v in product(*allowed):
            if not set("MRS").intersection(v):
                continue
            if any(
                x in "RS" and v[(i - 1 if e[i] else i + 1) % 5] == "A"
                for i, x in enumerate(v)
            ):
                continue
            total = v.count("J")
            total += sum(v[i - 1] == x and x in "AX" for i, x in enumerate(v))
            for i, x in enumerate(v):
                if x == "M":
                    total += 2
                if x not in "RS":
                    continue
                other = v[(i + 1 if e[i] else i - 1) % 5]
                if x == "R" and other in "MS":
                    continue
                total += 1 + (x == "S" and other == "R")
            assert total >= 4, (e, v, total)
            counts[total] += 1
    print("five-cycle orders, minimum saving", sum(counts.values()), min(counts))


def mixed():
    # M3 and M4 with two boundary edges on the triangle.
    # The M4 and M5 corners with a high tip are handled in the proof.
    out = set()
    for a, b, c, d in product((5, 6), repeat=4):
        k = (a, b, c, d).count(5)
        out.add(Corner((a, b, 7, c, d), 0, "U" if k == 3 else "M"))
    for a, b, c, d in product((5, 6), (4, 5, 6), (5, 6), (5, 6)):
        if b == 4 and max(a, c) < 6:
            continue
        k = (a, b, c).count(5) + 2 * (b == 4)
        w = (a, b, c, 7, d)
        for t in (w, w[::-1]):
            out.add(Corner(t, 0, "R" if k == 3 else "M"))
    for a, b, c in product((5, 6), repeat=3):
        out.add(Corner((a, 7, b, 7, c), 0, "M"))
    return out


def cost(x, y):
    if x.kind in "ACD" and y.kind in "ACD":
        return edge_cost(x, y)
    a, b = x.s[::-1], y.s
    assert a[0] == b[0] < 7
    if a[0] == 5 and a[1] == b[1] == 7:
        # A restoration still to cover at R, once per eligible end.
        return (x.kind == "R" and y.kind != "M") + (y.kind == "R" and x.kind != "M")
    for v, w, side, other in ((a, b, x, y), (b, a, y, x)):
        if (side.kind in "AC" and side.amount > 0 and other.kind in "RU"
                and w[:3] == (6, 4, 5)):
            return None  # The far-boundary masks of KEMPE_GAPS.
        if v[0] == 5 and v[1] <= 5 and (w[1] <= 5 or degrees(w[1:4]) == (6, 6, 5)):
            if v[1] == 4 or w[1] == 4:
                return None  # The forced high vertex would touch a private five.
            return -2
    return 0


def unpaid(groups):
    options = sorted(set(corners(groups)) | mixed())
    at = defaultdict(list)
    for x in options:
        at[x.s[0], x.s[4]].append(x)
    total = 0
    for x in options:
        if x.kind not in "RU":
            continue
        for tip in (5, 6, 7):
            for y, z in product(at[x.s[4], tip], at[tip, x.s[0]]):
                total += 1
                fees = cost(x, y), cost(y, z), cost(z, x)
                if None not in fees and y.amount + z.amount + sum(fees) > 0:
                    yield x, y, z
    print("corner types, ordered triples", len(options), total)


MASKS = """
566667775777 577765666777 655766566777 557757755777 556667776577
575567775777 557755777756 557766577756 557777756577 556667756777
655766577756 575567776557 655777756577 557777566557 657766557775
""".split()


def covers(w, mask):
    for v in (w, w[:1] + w[:0:-1]):
        for i in (0, 4, 8):
            u = v[i:] + v[:i]
            if u[::4] == mask[::4] and all(x <= y for x, y in zip(u, mask, strict=True)):
                return True
    return False


def triangles(groups, solve):
    triples = list(unpaid(groups))
    words = {least(degrees(x.s[:4] + y.s[:4] + z.s[:4])) for x, y, z in triples}
    print("positive triples, degree words", len(triples), len(words))
    masks = [tuple(map(int, s)) for s in MASKS]
    assert all(any(covers(w, m) for m in masks) for w in words)
    tests = {("corners", m): triangle(m)[:2] for m in masks}
    assert solve(tests) == tests.keys()


def check(tmp):
    cycles()
    sides = marked_sides(tmp)
    assert len(sides) == 202
    groups = single(tmp)
    exe = tmp / "subsets"
    src = Path(__file__).with_name("check_kempe_subsets.cpp")
    run(["g++", "-std=c++20", "-O3", "-march=native", "-fopenmp", src, "-o", exe], check=True)
    solve, report = checker(exe)
    isolated(sides, solve)
    upper(exe, sides, groups)
    triangles(groups, solve)
    report()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    with TemporaryDirectory() as name:
        check(Path(name))
