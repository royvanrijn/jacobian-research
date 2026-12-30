"""Finite permutation and inertia identities in HECKE_FOUR_SPIN.md. Python 3."""
from collections import Counter
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
import sys


def e(u, v):
    return int(bool(u and v and u != v))


def mul(g, h):
    s, x, y, c = g
    t, u, v, d = h
    return (tuple(s[i] for i in t), x ^ s[u], y ^ s[v], c ^ d ^ e(y, s[u]))


def act(g, point):
    s, x, y, c = g
    v, b = point
    return (s[v] ^ x, b ^ c ^ e(y, s[v]))


def check_group():
    V = range(4)
    points = list(product(V, range(2)))
    matrices = [(0,) + p for p in permutations((1, 2, 3))]
    group = list(product(matrices, V, V, range(2)))
    assert len({tuple(act(g, v) for v in points) for g in group}) == 192
    assert {act(g, (0, 0)) for g in group} == set(points)
    one = group[0]
    inv = {}
    for g, h in product(group, repeat=2):
        k = mul(g, h)
        assert all(act(k, v) == act(g, act(h, v)) for v in points)
        if k == one:
            inv[g] = h
    assert len(inv) == len(group)
    sig = ((0, 1, 3, 2), 0, 0, 0)
    # Right cosets g<sig>. Fixed cosets over Frobenius sig are the markings.
    def rep(g):
        return min(g, mul(g, sig))
    embs = sorted(set(map(rep, group)))
    fixed = [h for h in embs if rep(mul(sig, h)) == h]
    assert len(embs) == 96 and len(fixed) == 8
    for px, py in product((0, 1), repeat=2):
        good = [h for h in fixed if h[1:3] == (px, py)]
        assert len(good) == 2
    for h in group:
        assert mul(h, sig)[3] == h[3] == mul(sig, h)[3]
        assert h[3] ^ inv[h][3] == e(h[1], h[2])
    def edge(i, j):
        return mul(inv[i], j)[3]
    counts = Counter((edge(i, j), edge(j, i)) for i, j in product(embs, repeat=2))
    assert counts == {(0, 0): 2880, (1, 1): 2880, (1, 0): 1728, (0, 1): 1728}
    assert all(not edge(i, i) and sum(edge(i, j) for j in embs) == 48 for i in embs)
    forward = [v for v in points if v[1]]
    assert sorted(1 if act(sig, v) == v else 2 for v in forward) == [1, 1, 2, 2]
    print('192 group elements, 96 embeddings, 8 markings, 2 normalized')
    print('Directed pairs by forward and reverse labels', sorted(counts.items()))


def check_inertia():
    # Coordinates are already transported by h, so h's determinant on mu_4
    # is included in the transported value of Gamma(h^{-1}).
    vectors = list(product(range(4), repeat=2))
    cases = 0
    for x, y, c in product(vectors, vectors, range(4)):
        pairing = (y[0]*x[1] - y[1]*x[0]) % 4
        inverse = (-c - pairing) % 4
        # The direct expansion inserts an inertial -1 between h and h^{-1}.
        conj = (c + inverse - pairing) % 4
        assert conj == 2*e(x[0] % 2 + 2*(x[1] % 2), y[0] % 2 + 2*(y[1] % 2))
        cases += 1
    print(cases, 'transported four-torsion inertia tests')


def check_anchor():
    # Sage implementation with integer roots, separate from the C++ row count.
    sys.path.insert(0, str(Path(__file__).resolve().parents[4] /
                           'unpublished/universal-binary-codes'))
    from verify import ZZ, forms, half_count
    grams = forms()

    def coefficient(n):
        return sum(half_count(f, n) for f in grams)

    triple = (13, 137, 181)
    w = 487
    for v in (*triple, w):
        assert ZZ(v).is_prime(proof=True) and ZZ(v).kronecker(431) == -1
        assert v % 4 == (3 if v == w else 1)
    old = [coefficient(3*i*j) for i, j in combinations(triple, 2)]
    new = [coefficient(i*w) for i in triple]
    c = coefficient(prod(triple)*w)
    assert all(v % 4 == 0 for v in old)
    assert [v % 4 for v in new] == [0, 0, 2] and c == -208
    print('Anchor at 487, pair coefficients', old, new, 'and full coefficient', c)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check_group()
    check_inertia()
    if sys.argv[1:] == ['--anchor']:
        check_anchor()
    elif sys.argv[1:]:
        raise SystemExit("Use --anchor with the SageMath Python interpreter")
