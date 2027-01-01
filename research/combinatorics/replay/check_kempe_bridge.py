"""Incidences between branching sevens. CPython 3.12 and g++ 13.3."""

from collections import Counter
from itertools import permutations
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from check_kempe_continuation import marked_sides, paired
from check_kempe_flow import star
from check_kempe_mixed import OFFSET, encode
from check_kempe_paths import degrees, share
from check_kempe_pentagon import delete
from check_kempe_transfer import three

# Orient a side at X from a to b. In FIVE the first tip a is a five
# and the next position may lose a path endpoint. Keep a five there
# exact or retain it. The last two tests include a private mark.
FIVE = ("557775", "577756", "577755", "555776", "567775", "577566", "556666")
PRIVATE = ("546676", "546766")
SIX = ("665775", "657755", "677556", "675566", "666655", "657756", "655666")


def word(s):
    return "".join(map(str, s))


def fits(x, mask):
    w = tuple(map(int, mask))
    if (w[0], w[5]) != (x[0], x[5]):
        return False
    if w[0] == 5 and w[1] == 6 and x[1] < 6:
        return False
    return all(a <= b for a, b in zip(degrees(x), w, strict=True))


def coverage(sides):
    possible = {5: set(), 6: set()}
    for x in sides:
        if share(x) <= 0:
            continue
        if x[0] == 5:
            if not any(fits(x, w) for w in FIVE):
                assert word(x) in PRIVATE
            possible[5].add(degrees(x))
        elif share(x) >= 2 or x[4:] == (7, 5):
            assert any(fits(x, w) for w in SIX)
            possible[6].add(degrees(x))
        if x[:2] == (5, 7) and x[5] == 5:
            assert x[4] <= 5
        if share(x) == 4 and x[4] != 4:
            assert word(x) == "546755"
    print("degree sides at five and six", len(possible[5]), len(possible[6]))


def junctions():
    # y = Z,a,X,b,T,c,d. On X,y the outside cycle is x,T,c,d,Z.
    for mask in FIVE + PRIVATE:
        x = tuple(map(int, mask))
        for c, d in ((5, 6), (6, 5)):
            n, g, l = star(degrees(x) + (7, c, d, 7), True)
            z = l[9]
            v = (z + 1) % n
            assert g[z] == {n + 1, l[0], l[8]}
            assert g[v] == ({l[0], l[1]} if x[1] < 7 else {l[0]})
            extra = {z: 7, v: 5}
            if mask in PRIVATE:
                u = (v + 1) % n
                assert g[u] == {l[1], l[2]}
                extra[u] = 6
            yield "five", *delete(n, g, extra), 2

    for mask in SIX:
        x = tuple(map(int, mask))
        n, g, l = star(x + (7, 6, 5, 7), True)
        z = l[9]
        assert g[z] == {n + 1, l[0], l[8]} and g[z - 1] == {l[8]}
        yield "six", *delete(n, g, {z: 7, z - 1: 5}), 2

    # On Z,y with Z a branch having d in its pair, keep the low
    # singleton at Z and b at y at degree at most six.
    n, g, l = star((5, 5, 7, 6, 7, 5, 7, 6, 7, 6), True)
    (u,) = (v for v in g[l[0]] if v < n)
    assert g[u] == {l[9], l[0], l[1]}
    yield "beta", *delete(n, g, {u: 6}), 2


def isolated(sides):
    for t in sorted({degrees(x) for x in sides if x[0] == 6 and share(x) >= 2}):
        n, g, l = star((6, 6, 5, 5, 7, 5, 7, t[5], 7, 6), True)
        h = l[8]
        assert g[h] == {n + 1, l[7], l[9]} and 0 < h < n - 1
        n, g = delete(n, g, {h: 7})
        positions = range(h - 1, h + 3)
        assert [len(g[i]) for i in positions] == [2, 1, 1, 2]
        extra = {i: v for i, v in zip(positions, t[4:0:-1], strict=True) if v < 7}
        yield "isolated", *delete(n, g, extra), 2


def helpers():
    for t in sorted(set(permutations((5, 6, 6, 7)))):
        n, g, l = star((6,) + t + (5, 7, 5, 7, 6), True)
        d = l[8]
        assert g[d] == {n + 1, l[7], l[9]} and g[d - 1] == {l[7]}
        yield "helper", *delete(n, g, {d - 1: 5, d: 7}), 2


def extensions(sides):
    # At h=2 and an extension at a, the side at Z cannot receive.
    # After Z on the link of U read from d to k.
    words = sorted({degrees(x) for x in sides if x[0] == 6 and share(x) > 0})
    assert len(words) == 34
    for t in words:
        w = (6, 7, t[5], 7, 5, 5, 7, 5, 7, 6)
        n, g = paired(w)
        (u,) = (v for v in g[n] if v < n and n + 2 in g[v] and n + 3 in g[v])
        assert g[u] == {n, n + 2, n + 3}
        n, g = delete(n, g, {u: 7})
        pp = [(u - 1 + i) % n for i in range(4)]
        assert [len(g[i]) for i in pp] == [2, 1, 1, 2]
        low = {i: v for i, v in zip(pp, t[1:-1], strict=True) if v < 7}
        yield "extension", *delete(n, g, low), 2


def heavy():
    # m=2, h=1 at a demand on a compulsory branch beside b.
    for k in (5, 6):
        for t in (5, 6):
            w = (6, 7, k, 7, t, 5, 7, 5, 7, 5)
            yield "heavy", *three(w, (5, 5, 6, 7, 5, 5)), 2


def check(exe):
    sides = marked_sides(exe.parent)
    assert len(sides) == 202
    coverage(sides)
    tests = [*junctions(), *isolated(sides), *helpers(), *extensions(sides), *heavy()]
    assert len(tests) == 90
    data = "".join(encode(i, n, adj, k) for i, (_, n, adj, k) in enumerate(tests))
    result = run([exe], input=data, capture_output=True, check=True, text=True)
    rows = sorted(tuple(map(int, line.split())) for line in result.stdout.splitlines())
    ranks, spokes, sweeps, rims = Counter(), Counter(), Counter(), Counter()
    for i, ((tag, n, adj, k), row) in enumerate(zip(tests, rows, strict=True)):
        j, r, initial, left, code = row
        assert i == j and n == r and initial > 0 and code > 0, (tag, row)
        rims[tag] = max(rims[tag], r)
        if code >= OFFSET:
            v, u = divmod(code - OFFSET, 64)
            assert left > 0 and v < k and u in adj[n + v]
            spokes[tag] += 1
            print("missing spoke", tag, row, (n + v, u))
        else:
            assert not left
            ranks[tag] += 1
            sweeps[tag] = max(sweeps[tag], code)
    print("family, complete rankings, missing spokes, maximum rim and sweeps")
    for tag in rims:
        print(tag, ranks[tag], spokes[tag], rims[tag], sweeps[tag])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    src = Path(__file__).with_name("check_kempe_subsets.cpp")
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "subsets"
        run(["g++", "-std=c++20", "-O3", "-march=native", "-fopenmp", src, "-o", exe], check=True)
        check(exe)
