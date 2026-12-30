"""Directed regular-disk graph for HECKE_KUMMER_INITIALIZATION.md."""
from itertools import product
from math import gcd

from check_kummer_diagonal_431 import D, F, Q, cubic, mod, primes, tables

if not __debug__:
    raise RuntimeError("Enable assertions")


def chi(a, p):
    assert a % p
    return 1 if pow(a, p // 2, p) == 1 else -1


xy = [{v: P for P, v in table.items() if P and P[1]} for table in tables]
units = range(1, 32, 2)


def label(i, j, h, l, u):
    """269-part nonzero. Drop the first character on the odd diagonal."""
    assert i % 2 == h % 2 and i % 16
    a, d = min(((i*b + 16*e) % 32, (h*b + 8*e) % 16)
               for b in units for e in (0, 1))
    return a, j, d, l, (0 if i % 2 else u)


def graph():
    edges = {}
    for i, j, h, l, u in product(range(32), range(2), range(16), range(2), (-1, 1)):
        if not i % 16 or (i-h) % 2:
            continue
        v = label(i, j, h, l, u)
        out = edges.setdefault(v, set())
        y = xy[0][i, j][1]
        for b in range(1, 33):
            a, t = b*i % 32, b*j % 2
            if not a % 16:
                continue
            ratio = chi(y * xy[0][a, t][1], 61)
            for c in (1, ratio):  # elliptic or ratio multiplier
                out.add(label(a, t, b*h, b*l % 2, u*c))
        for b in (-1, 1):
            a = (b*i+16) % 32
            assert chi(y * xy[0][a, j][1], 61) == 1
            assert label(a, j, b*h+8, l, u) == v
    return edges


def reachable(edges, seeds):
    seen = set(seeds)
    queue = list(seen)
    while queue:
        for v in edges[queue.pop()] - seen:
            queue.append(v)
            seen.add(v)
    return seen


def check_graph():
    edges = graph()
    sources = set(edges) - {w for v in edges for w in edges[v] if w != v}
    odd = {v for v in edges if v[0] % 2}
    assert len(edges) == 128 and len(odd) == 16
    assert len(sources) == 114 and odd <= sources
    assert len(reachable(edges, odd)) == 24
    assert reachable(edges, sources) == set(edges)
    # No other angular class is reached on the odd diagonal.
    for v in odd:
        assert reachable(edges, {v}) & odd == {v}
    assert all(v[1] == v[3] == 0 for v in set(edges)-sources)
    assert label(2, 0, 2, 0, 1) not in sources
    assert label(2, 1, 2, 1, 1) in sources
    # Double from i=8,j=0 into the 61 star disk, leaving l=0.
    halves = {2*h % 4304 for h in range(0, 4304, 2) if h % 269}
    assert halves == {h for h in range(0, 4304, 4) if h % 269}
    assert {gcd(h, 16) for h in halves} == {4, 8, 16}
    # Matched translation adds 8 mod 16 and retains the short bit.
    assert {(h+2152) % 4304 for h in range(8, 4304, 16) if h % 269} == {
        h for h in range(0, 4304, 16) if h % 269}
    print("Regular graph: 16 odd and 98 even sources reach all 128 vertices.")


def logs(p):
    for base in range(2, p):
        values = {pow(base, j, p): j for j in range(p-1)}
        if len(values) == p-1:
            return values
    raise AssertionError("no generator")


def check_zero_component():
    # Keep both long indices fixed up to simultaneous odd scaling.
    # Columns generate a lattice in Z^2 containing both periods.
    log1, log2 = map(logs, primes)
    for step in (1, 2):
        indices = set()
        for j, l, q in product(range(2), range(2), range(1, 16//step, 2)):
            Y = [(log1[xy[0][b*step % 32, j][1]],
                  log2[xy[1][269*q*b*step % 4304, l][1]]) for b in units]
            (s, t) = Y[0]
            cols = [(60, 0), (0, 8688)] + [(x-s, y-t) for x, y in Y]
            index = gcd(*(a*d-b*c for a, b in cols for c, d in cols))
            indices.add(index)
            assert all(y % 2 == 0 and x % step == 0 for x, y in cols)
        assert indices == ({2} if step == 1 else {8, 24})
    print("Ordinate ratio indices on the zero 269-component: 2 and 8 or 24.")


def check_digits():
    c = Q(-19321, 2536)
    for p, table in zip(primes, xy):
        assert all((3*x*x - 139) % p for x, y in table.values())
        assert chi(mod(139-3*c*c, p), p) == 1
        assert chi(mod(D*cubic(F, c)/p**2, p), p) == 1
        exceptional = {v for v, (x, y) in table.items() if not x}
        if p == 61:
            assert exceptional == {(8, 1), (24, 1)}
            K = mod(634**2*cubic(F, c)*cubic(F, 0)/(p*c)**2, p)
            assert K == 25
            assert all((u*u+K) % p or ((48*u**5)**2+K) % p for u in range(1, p))
        else:
            assert exceptional == {(1076, 0), (3228, 0)}
    # Specialize the gluing section at 61 on two nodal models.
    for s, k, sign in ((1, 53, -1), (3, 50, 1)):
        assert mod(Q(s*s, 634**3), 61) == k
        assert chi((31*39-k)**2-4*39**3, 61) == sign
    assert mod(3*c, 61) == 31 and mod(3*c*c-139, 61) == 39
    print("Derivative, graph character, zero-abscissa and nodal tests passed.")


check_graph()
check_zero_component()
check_digits()
