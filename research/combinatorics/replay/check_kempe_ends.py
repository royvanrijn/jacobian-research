"""Transfer across a single six after a run of fives. CPython 3.12."""
from collections import Counter

from check_kempe_adjacent import projected_basis, signatures
from check_kempe_charge import disk, failures
from check_kempe_ring_controls import can_fill, ring_words
from check_kempe_seven import grow, wheel


def check(shared, b):
    # h is the high centre. x contributes twice, u is the separating six,
    # w is the tip on hu other than x. It need not have degree five.
    if shared:
        assert b == 5
        n, adj = grow(wheel([7, 5, b, 6, 6]), 3, [6])
        x, h, u, w = n+1, 5, n+6, 4
        assert adj[u] == {n, x, 2, 3, 4, 5}
        expected = 1046, (3138, 2284, 2081), 1
    else:
        n, adj, link = disk((5, b, 6, 6, 7))
        x, h, u, w = n, link[-1], link[-2], n-2
        assert adj[u] == {x, link[-3], n-4, n-3, n-2, h}
        expected = (116, (348, 272, 262), 1) if b == 5 else (459, (1377, 1223, 1061), 2)
    assert h == w+1 < n and h in adj[x] and u in adj[x]

    live = {w for w in ring_words(n) if not can_fill(w, adj)}
    groups = {(w, h): set(signatures(w, h)) for w in sorted(live) for h in (1, 2, 3)}
    while live:
        groups = {i: {s for s in cols if all(v in live for v, t in s)}
                  for i, cols in groups.items() if i[0] in live}
        drop = {v for (v, t), cols in groups.items() if not cols}
        if not drop:
            break
        live -= drop
    assert live and all(max(v) >= 2 for v in live)
    size, basis = projected_basis(sorted(live), groups)
    result = len(live), size, len(basis)
    assert result == expected
    print('shared' if shared else 'private', b, n, result, flush=True)
    counts = [Counter() for row in basis]
    for v in live:
        if any(row[v] for row in basis):
            for e in failures(adj, v):
                for counter, row in zip(counts, basis, strict=True):
                    counter[e] += row[v]

    for row, counts_e in zip(basis, counts, strict=True):
        def weight(i, j):
            return counts_e[max(i, j), min(i, j)]

        s = weight(h, x)
        assert s == weight(u, x)
        a = weight(h, u)
        assert 4*weight(u, w) == 2*a+s
        if shared:
            assert a == 5*s
        elif b == 5:
            assert a == 2*s
        else:
            assert a == 2*s + 12*row[tuple(map(int, '010102013'))]


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    check(False, 5)
    check(False, 6)
    check(True, 5)
