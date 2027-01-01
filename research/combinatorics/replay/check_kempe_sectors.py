"""Accounting at corners of high triangles. CPython 3.12 and g++ 13.3."""

from collections import defaultdict
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import NamedTuple

import check_kempe_triangle as edge
from check_kempe_flow import expose
from check_kempe_paths import degrees


class Corner(NamedTuple):
    s: tuple
    amount: int   # twice the contribution to this triangle
    kind: str     # A or C for one high block and D for two


def corners(groups):
    out = set()

    def add(s, amount, kind):
        for v in (s, s[::-1]):
            out.add(Corner(v, amount, kind))

    # Two high blocks. The two gaps have lengths 2,1 or 1,1.
    for u, v, f in product((5, 6), repeat=3):
        add((u, v, 7, 7, f), -(u, v).count(6), "D")
    for u, v in product((5, 6), repeat=2):
        add((u, 7, 7, 7, v), -2, "D")
        add((u, 7, 7, v, 7), -1, "D")

    # A corner with two high tips has no contribution. Mask the rest.
    add((7,) * 5, 0, "C")
    low = {
        w + (7,) * (6 - m) for m in range(1, 6)
        for w in product((5, 6), repeat=m) if w.count(5) <= 1
    }
    for arm in groups[2] | groups[3] | low:
        v = arm[:5]
        c = v.count(5) + 2 * v.count(4)
        if v.count(7) == 4:
            c = 0  # full debit at the singleton
        add(v, (1 + (v[4] < 7)) * (c - 2), "A" if v[4] < 7 else "C")
    return sorted(out)


def edge_cost(x, y):
    # Return an upper bound on g - 2*beta or None for an impossible edge.
    a, b = x.s, y.s
    assert a[4] == b[0]
    if a[4] == 7:
        return 0
    if x.kind != "D" and y.kind != "D":
        # The two-arm bound forces beta when the two shares sum positively.
        total = x.amount // (1 + (x.kind == "A")) + y.amount // (1 + (y.kind == "A"))
        if total > 0:
            assert a[3] < 7 or b[1] < 7
            return -2 if a[4] == 5 else None
    if a[4] == 6:
        return 0
    if a[3] == b[1] == 7:
        return 1  # g/2
    for v, w in ((a[::-1], b), (b, a[::-1])):
        # Two of the beta tests in the edge calculation.
        if v[1] <= 5 and (w[1] <= 5 or degrees(w[1:4]) == (6, 6, 5)):
            return -2
    return 0


def unpaid(groups):
    options = corners(groups)
    total = 0
    for x in options:
        if x.kind != "D":
            continue
        for y in options:
            if x.s[4] != y.s[0]:
                continue
            for z in options:
                if y.s[4] != z.s[0] or z.s[4] != x.s[0]:
                    continue
                total += 1
                costs = [edge_cost(x, y), edge_cost(y, z), edge_cost(z, x)]
                if None in costs:
                    continue
                if x.amount + y.amount + z.amount + sum(costs) > 0:
                    yield x, y, z
    print("corner types, ordered triples", len(options), total)


def mask(x):
    # At a positive C corner keep the first pair of adjacent fives
    # from the low tip. All preceding low positions are kept as sixes.
    s = x.s
    if x.kind != "C" or x.amount <= 0:
        return degrees(s)
    if s[0] == 7:
        return mask(Corner(s[::-1], x.amount, x.kind))[::-1]
    i = next(i for i in range(3) if max(s[i], s[i + 1]) <= 5)
    result = (6,) * i + (5, 5) + (7,) * (3 - i)
    assert result[0] == s[0] and result[4] == s[4]
    assert all(v <= u for v, u in zip(degrees(s), result))
    return result


def least(w):
    # Preserve the three common tips as a set.
    return min(v[i:] + v[:i] for v in (w, w[:1] + w[:0:-1]) for i in (0, 4, 8))


def triangle(s):
    # Positions 0, 4, 8 are common tips. Each centre sees five consecutive
    # positions of the outer cycle as well as both other centres.
    assert len(s) == 12
    width = [v - 4 - (i % 4 == 0) if v < 7 else 0 for i, v in enumerate(s)]
    n = sum(width) + s.count(7) + sum(v < 7 and s[i - 1] == 7 for i, v in enumerate(s))
    adj = [set() for _ in range(n + 3 + 12 - s.count(7))]

    def join(u, v):
        assert u != v and u not in adj[v]
        adj[u].add(v)
        adj[v].add(u)

    for i in range(3):
        join(n + i, n + (i + 1) % 3)
    p, inside = 0, n + 3
    link = []
    for i, v in enumerate(s):
        if v == 7:
            u = p
            p += 1
        else:
            u = inside
            inside += 1
            for j in range(p, p + width[i] + 1):
                join(u, j % n)
            p += width[i] + (s[(i + 1) % 12] == 7)
        link.append(u)
        join(n + i // 4, u)
        if i % 4 == 0:
            join(n + (i // 4 - 1) % 3, u)
    for i, u in enumerate(link):
        if u >= n or link[i - 1] >= n:
            join(u, link[i - 1])
    assert p == n and inside == len(adj)
    assert [len(row) for row in adj[n:]] == [7, 7, 7] + [v for v in s if v < 7]
    return n, adj, link


def refine(t):
    x, y, z = t
    assert x.kind == "D" and y.kind == z.kind == "C"
    if x.s[1] == 7:
        x, y, z = (Corner(v.s[::-1], v.amount, v.kind) for v in (x, z, y))
    assert x.s[:4] == (5, 6, 7, 7)
    assert y.amount == z.amount == 1 and z.s[0] == 7
    assert z.s[2:] in ((5, 5, 5), (6, 4, 5))
    # Keep one more letter of the last corner and any private mark there.
    return x.s[:4] + mask(y)[:4] + (7, 7) + z.s[2:4]


def mixed_links():
    # At a T vertex record q, the number of isolated high positions,
    # and the lengths of the nonempty low gaps.
    forms = set()
    for w in product((0, 1), repeat=7):
        high = [i for i, v in enumerate(w) if v]
        q = len(high)
        if q < 3:
            continue
        isolated = sum(w[i - 1] == w[(i + 1) % 7] == 0 for i in high)
        if isolated in (0, q):
            continue
        gaps = sorted((i - j - 1) % 7 for i, j in zip(high, high[-1:] + high[:-1]))
        assert q - gaps.count(0) == 1 + isolated
        forms.add((q, isolated, tuple(g for g in gaps if g)))
    assert forms == {
        (3, 1, (1, 3)), (3, 1, (2, 2)), (4, 1, (1, 2)),
        (4, 2, (1, 1, 1)), (5, 1, (1, 1)),
    }
    print("mixed link forms", sorted(forms))


def check(tmp):
    mixed_links()
    exe, groups = edge.check(tmp)
    cases = defaultdict(list)
    for t in unpaid(groups):
        word = sum((mask(x)[:4] for x in t), ())
        cases[least(word)].append(t)
    print("unpaid ordered triples, base masks", sum(map(len, cases.values())), len(cases))
    ok = edge.solve(exe, [triangle(w)[:2] for w in sorted(cases)])
    extra = {
        refine(t) for w, done in zip(sorted(cases), ok, strict=True)
        if not done for t in cases[w]
    }
    patches = []
    for w in sorted(extra):
        n, adj, link = triangle(degrees(w))
        if w[11] == 5:
            patches.append((n, adj))
            continue
        assert w[11] == 4 and w[10] == 6 and w[0] == 5
        a, b = sorted(u for u in adj[link[11]] if u < n)
        assert a == 0 and b == n - 1
        assert adj[a] == {link[11], link[0], link[1]}
        assert adj[b] == {link[10], link[11]}
        for k in (0, 1):
            patches.append(expose(n, adj, {a: k, b: 2}))
    print("refined", len(extra))
    assert all(edge.solve(exe, patches))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    with TemporaryDirectory() as name:
        check(Path(name))
