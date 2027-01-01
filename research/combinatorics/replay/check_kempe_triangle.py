"""Boundary edges of high triangles at sevens. CPython 3.12 and g++ 13.3."""

from collections import Counter
from itertools import combinations, product
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import check_kempe_paths as paths
from check_kempe_chain import extend, least
from check_kempe_flow import expose, star
from check_kempe_mixed import OFFSET, encode

HERE = Path(__file__).parent


def positive_shape(side):
    # A 4 denotes a private five. At a six-tip the pair can be anywhere.
    if side[0] == 5:
        return side[:3] in ((5, 5, 5), (5, 4, 6))
    deg = paths.degrees(side)
    return any(v == u == 5 for v, u in zip(deg, deg[1:]))


def single(tmp):
    # The low gap begins at the low common tip. A private five must be
    # internal and next to a six. Use the single-star tests of the path proof.
    src = (HERE / "check_kempe_rings.cpp").read_text()
    kernel, main, _ = src.partition("int main(")
    assert main and kernel.count("return -left;") == 1
    exe = tmp / "paths"
    run(
        ["g++", "-std=c++20", "-O3", "-x", "c++", "-", "-o", exe],
        input=kernel.replace("return -left;", paths.SPOKES) + paths.DRIVER,
        text=True,
        check=True,
    )
    counts = Counter()
    groups = {2: set(), 3: set()}
    with paths.tester(exe, counts) as test:
        for m in range(2, 6):
            high = (7,) * (7 - m)
            for low in product((4, 5, 6), repeat=m):
                if low < low[::-1]:
                    continue
                if any(
                    i in (0, m - 1) or max(low[i - 1], low[i + 1]) != 6
                    for i, v in enumerate(low) if v == 4
                ):
                    continue
                c = low.count(5) + 2 * low.count(4)
                if c < 2:
                    continue
                if c > 3 or (c == 3 and not all(map(positive_shape, (low, low[::-1])))):
                    assert paths.excluded(high + low, test), low
                    continue
                for side in (low, low[::-1]):
                    groups[c].add(side + high[:-1])
    print("single-star family, complete rankings, missing errors, inconclusive")
    for tag in ("single", "single mark"):
        assert not counts[tag, "skip"]
        print(tag, *(counts[tag, k] for k in ("rank", "spoke", "open")))
    print("neutral and positive sides", len(groups[2]), len(groups[3]))
    return groups


def two_fives(i, j):
    return (6,) * i + (5,) + (6,) * (j - i - 1) + (5,) + (7,) * (5 - j)


def masks():
    # Orient both sides from the low common tip to the high common tip.
    # A 7 in a mask retains the position, even when it has low degree.
    for j in (1, 3, 4):
        yield two_fives(0, 1), two_fives(0, j)
    for s in ((5, 5, 5), (5, 4, 6)):
        yield s + (7,) * 3, two_fives(0, 2)
    for i in range(1, 4):
        s = two_fives(i, i + 1)
        options = [two_fives(j, k) for j, k in combinations(range(1, 5), 2)]
        options += [(6,) * j + (4, 6) + (7,) * (4 - j) for j in range(1, 4)]
        for t in options:
            if max(s[4], t[4]) == 7:
                yield s, t


def fits(side, mask):
    if side[0] != mask[0] or side[5] != mask[5]:
        return False
    # The outer neighbour of a common five can itself be deleted.
    # This can leave a zero-edge path at either flanking five.
    if side[0] == 5 and max(side[1], 5) != max(mask[1], 5):
        return False
    for i, v in enumerate(mask):
        if v == 4:
            # No lengthening or retention at either neighbour of a mark.
            if side[i - 1:i + 2] != mask[i - 1:i + 2]:
                return False
        elif max(side[i], 5) > v:
            return False
    return True


def coverage(groups, pairs):
    count = 0
    for s in groups[3]:
        for t in groups[2] | groups[3]:
            # When both gaps have length five apply the path proof.
            if s[0] != t[0] or max(s[4], t[4]) != 7:
                continue
            assert any(fits(s, a) and fits(t, b) for a, b in pairs), (s, t)
            count += 1
    print("ordered side pairs, masks", count, len(pairs))


def solve(exe, patches):
    # Test every edge at the first two centres. In a triangle this is a
    # subset of the available tests and suffices for the exclusions.
    data = "".join(encode(i, *patch, 2) for i, patch in enumerate(patches))
    res = run([exe], input=data, capture_output=True, check=True, text=True)
    rows = sorted(tuple(map(int, row.split())) for row in res.stdout.splitlines())
    ok = []
    counts = Counter()
    for i, ((n, adj), row) in enumerate(zip(patches, rows, strict=True)):
        j, r, initial, left, code = row
        assert j == i and n == r and initial > 0
        if code >= OFFSET:
            a, b = divmod(code - OFFSET, 64)
            assert 0 < left <= initial and a in (0, 1) and b in adj[n + a]
            counts["missing"] += 1
        elif code > 0:
            assert left == 0
            counts["rank"] += 1
        else:
            assert code == -left < 0
            counts["open"] += 1
        ok.append(code > 0)
    print("complete rankings, missing errors, inconclusive, maximum rim")
    print(counts["rank"], counts["missing"], counts["open"], max(n for n, _ in patches))
    return ok


def check(tmp):
    groups = single(tmp)
    pairs = list(masks())
    coverage(groups, pairs)
    # These two masks are also used independently of the charges.
    assert all((two_fives(0, 1), two_fives(0, j)) in pairs for j in (1, 3))
    exe = tmp / "subsets"
    src = HERE / "check_kempe_subsets.cpp"
    run(["g++", "-std=c++20", "-O3", "-march=native", "-fopenmp", src, "-o", exe], check=True)

    marked = [a + b[4:0:-1] for a, b in pairs]
    plain = sorted({least(paths.degrees(w)) for w in marked})
    print("two centres")
    ok = solve(exe, [star(s, True)[:2] for s in plain])
    excluded = dict(zip(plain, ok, strict=True))
    private, third = [], []
    for w in marked:
        d = paths.degrees(w)
        if excluded[least(d)]:
            continue
        n, adj, link = star(d, True)
        if 4 in w:
            assert n <= 15 and w.count(4) == 1
            private.extend(extend(d, w.index(4)))
        else:
            assert d[0] == 5 and max(d[1], d[9]) < 7
            v, = (u for u in adj[link[0]] if u < n)
            assert adj[v] == {link[0], link[1], link[9]}
            third.append(expose(n, adj, {v: 2}))

    print("two outside tips at a private five")
    assert all(solve(exe, private))
    print("outside neighbour at the common five")
    assert all(solve(exe, third))
    return exe, groups


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    with TemporaryDirectory() as name:
        check(Path(name))
