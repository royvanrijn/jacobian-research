"""Shared second coordinates in KEMPE_COMPATIBILITY.md. CPython 3.12.3."""
from collections import Counter

import check_kempe_parity as kp
from check_kempe_five import RIM, verify_surface

cuts = kp.cuts
vs = cuts.vertices


def check_small():
    rows = ('bcdef,afghc,abhijd,acjkle,adlmf,aemgb,bfmnoh,bgoic,chopj,'
            'cipkd,djpql,dkqnme,elngf,gmlqo,gnqpih,ioqkj,kponl')
    rings = [tuple(ord(c) - 97 for c in row) for row in rows.split(',')]
    faces = {tuple(sorted((i, r[t - 1], j)))
             for i, r in enumerate(rings) for t, j in enumerate(r)}
    adj = verify_surface(faces)
    assert adj == list(map(set, rings))
    v = 5
    rim = rings[v][2:] + rings[v][:2]
    old = tuple(map(int, '20131332301201023'))
    assert tuple(old[i] for i in rim) == RIM
    vertices = set(range(17))
    assert all(old[i] != old[j] for i in vertices - {v} for j in adj[i] - {v})

    def targets(w):
        if len(w) < 17:
            i = max(vertices - w.keys(), key=lambda t: len(adj[t] & w.keys()))
            for c in set(range(4)) - {w[j] for j in adj[i] & w.keys()}:
                yield from targets({**w, i: c})
        else:
            for c in range(3):
                yield sum(1 << i for i in vertices if w[i] in (3, c))

    def shared(x, z, domain):
        # Build the union of equal-bit graphs. A constant first coordinate
        # on this union asks complete() for an ordinary two-colouring.
        union = [0] * 17
        for i in domain:
            for j in adj[i] & domain:
                if any((w >> i ^ w >> j) & 1 == 0 for w in (x, z)):
                    union[i] |= 1 << j
        return next(cuts.complete(union, 0), None) is not None

    masks = [sum(1 << j for j in row) for row in adj]
    good = set(targets({v: 3, rim[0]: 0, rim[1]: 1}))
    for k in (1, 2):
        x = sum(1 << i for i in vertices if old[i] & k)
        assert next(cuts.complete(masks, x), None) is None
        counts = Counter()
        for z in good:
            d = x ^ z
            if not d & masks[v] & x:
                continue
            if not kp.connected(masks, d) or not kp.connected(masks, (1 << 17) - 1 - d):
                continue
            assert not any(shared(x, z, vertices - {v, u}) for u in rim)
            counts[shared(x, z, vertices - {v, *rim})] += 1
        assert (len(good), sum(counts.values()), counts[True]) == ((42, 21, 5) if k == 1 else (42, 23, 8))
        print('17 vertices, targets, repairs, shared exterior', len(good), sum(counts.values()), counts[True])


def components(a, domain, bit):
    return [c for m in (bit, ~bit) for c in cuts.components(a, domain & m)]


def subsets(parts):
    # First component fixed to divide out complementation.
    sums = [0]
    for part in parts[1:]:
        sums += [w | part for w in sums]
    return sums


def pair_ok(a, domain, bit, other):
    for i in vs(domain):
        equal = bit if bit >> i & 1 else ~bit
        equal2 = other if other >> i & 1 else ~other
        assert not (a[i] & domain & equal & equal2)


def possible(a, c, x, u):
    full = (1 << len(a)) - 1
    domain = full ^ 1 ^ (1 << u)
    b = next(c[0] | p for p in c[1:]
             if (c[0] | p) & domain not in (domain & x, domain & ~x))
    marks = (x if x & 1 else ~x) & a[0]
    assert marks >> u & 1 and marks.bit_count() == 2
    pair_ok(a, domain, x, b)
    for m in subsets(components(a, domain, x)):
        y = (b ^ m) & domain
        for d in subsets(components(a, domain, y)):
            for w in (d, d | 1, d | (1 << u), d | 1 | (1 << u)):
                if (w if not w & 1 else ~w) & marks != marks:
                    continue
                z = x ^ w
                t = next(cuts.complete(a, z), None)
                if t is None or not kp.connected(a, w) or not kp.connected(a, w ^ full):
                    continue
                # Check all three proper pairs and both marks directly.
                pair_ok(a, full, z, t)
                pair_ok(a, domain, x, y)
                pair_ok(a, domain, z, y)
                assert all((w ^ (w >> j)) & 1 for j in vs(marks))
                return True
    return False


def verify(n):
    if n in (237, 307):
        a, orbit, _ = kp.span.modified_disk(n == 307)
    else:
        a, seed = kp.span.fixture(n)
        orbit = cuts.kempe(a, seed)
    starts = sorted({x for x, _, _ in kp.trials(a, orbit)})
    counts = [0, 0, 0]
    for x in starts:
        c = next(c for c in orbit if all(x & p in (0, p) for p in c))
        marks = (x if x & 1 else ~x) & a[0]
        counts[sum(possible(a, c, x, u) for u in vs(marks))] += 1
    assert counts[0] == 0
    print(n, len(starts), *counts)
    return len(starts)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    check_small()
    print('order starts neither one both')
    assert sum(map(verify, (67, 81, 87, 99, 137, 142, 237, 307))) == 217
