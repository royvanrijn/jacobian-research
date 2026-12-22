"""Finite algebra in HECKE_EQUAL_FOUR_LAW.md. Python 3.12, standard library.

All tensors are formal. No arithmetic sampling or asymptotic verification.
"""
from collections import Counter
from itertools import combinations, product
from math import comb
from random import Random

from check_equal_four import hadamard, rank, smith, v2


def masks(n, j):
    return [sum(1 << i for i in t) for t in combinations(range(n), j)]


def check_tables():
    for r in (2, 3):
        n = 1 << r
        total = Counter()
        for p in product(range(2), repeat=comb(r, 2)):
            for c in range(4 if r == 3 else 1):
                f = {0: 4, **dict(zip(masks(r, 2), (2*x for x in p)))}
                if r == 3:
                    f[7] = c
                a = [[0]*n for _ in range(n)]
                for m, x in f.items():
                    for j in range(n):
                        a[m | j][j] += x << (m & j).bit_count()
                vals = smith(a)
                if c % 2:
                    expected = [0]+[2]*6+[4]
                elif any(p):
                    expected = [1, 2, 2, 3] if r == 2 else [1]*2+[2]*4+[3]*2
                elif c:
                    expected = [1]+[2]*6+[3]
                else:
                    expected = [2]*n
                assert vals == expected
                total[tuple(2*vals.count(i) for i in range(1, 5))] += 1
        print("degree", n, "Smith multiplicities at 2,4,8,16 and counts:", dict(total))


def bound(r):
    return max((min(2*k, r-k) - k + k.bit_count(), k) for k in range(r+1))


def exterior(q, k):
    """Sets of coordinates with odd matching parity, by multiplying factors."""
    layers = [{0}] + [set() for _ in range(k)]
    for t in q:
        for i in range(k, 0, -1):
            layers[i].symmetric_difference_update(t | u for u in layers[i-1] if not t & u)
    return layers


def wedge(a, b):
    out = set()
    for x in a:
        out.symmetric_difference_update(x | y for y in b if not x & y)
    return out


def contract(x, a):
    return {t ^ x for t in a if x & t == x}


def check_tensors(r, q):
    layers = exterior(q, r//3)
    full = (1 << r)-1
    for k in range(1, len(layers)):
        g, old = layers[k], layers[k-1]
        for x in masks(r, 1):
            assert contract(x, g) == wedge(contract(x, q), old)
        if not g:
            # Degree-two contractions of the dual lie in the contraction kernel.
            dual = {full ^ t for t in old}
            for w in masks(r, r-3*k+1):
                y = set()
                for pair in contract(w, dual):
                    y ^= contract(pair, q)
                assert not y
        if r == 3*k:
            dual = {full ^ t for t in old}
            assert rank(sum(1 << z for z in contract(x, dual)) for x in masks(r, 1)) == rank(
                sum(full ^ z for z in wedge({p}, old)) for p in masks(r, 2))


def jump_parity(r, k, p, q):
    full = (1 << r)-1
    if r == 3*k:
        return int(full in exterior(q, k)[k])
    assert r == 3*k-1
    m = int(full in wedge(p, exterior(q, k-1)[k-1]))
    # A cover with one overlap consists of a marked pair of intersecting
    # triples and a perfect partition of their complement.
    if k > 1:
        gamma = exterior(q, k-2)[k-2]
        for a, b in combinations(q, 2):
            if (a & b).bit_count() == 1 and full ^ (a | b) in gamma:
                m ^= 1
    return m


def inverse_test(r, p, q, rng):
    n = 1 << r
    mod = 8*n
    # Include arbitrary singletons and higher digits in U, then invert
    # and transform directly into the group basis by the character table.
    values = [1]
    for i in range(1, n):
        size = i.bit_count()
        x = rng.randrange(mod)
        if size in (2, 3):
            x = 2*x + int(i in p or i in q)
        values.append((x << max(1, size-2)) % mod)
    for i in range(r):
        for j in range(n):
            if (j >> i) & 1:
                values[j] += values[j ^ (1 << i)]
    inv = hadamard([pow(x, -1, mod) for x in values])
    d = r - min(map(v2, inv))
    maximum, k = bound(r)
    assert 0 <= d <= maximum
    if maximum > bound(r-1)[0]:
        assert (d == maximum) == bool(jump_parity(r, k, p, q))
    return d


def main():
    check_tables()
    rng = Random(43119417)
    for r in range(1, 501):
        top, k = bound(r)
        if top > bound(r-1)[0]:
            assert r in (3*k, 3*k-1)
            assert all(top > min(2*j, r-j)-j+j.bit_count() for j in range(r+1) if j != k)
        for a in range(3, top+1):
            j = (r-a+2)//3
            # Maximum over full-triple records up to the cutoff.
            assert max(t+t.bit_count() for t in range(j+1)) >= top-a+1
    for r in range(2, 11):
        pairs, triples = masks(r, 2), masks(r, 3)
        if r <= 4:
            for z in range(1 << (len(pairs)+len(triples))):
                chosen = {u for i, u in enumerate(pairs+triples) if (z >> i) & 1}
                inverse_test(r, chosen.intersection(pairs), chosen.intersection(triples), rng)
        for _ in range(48):
            p = {m for m in pairs if rng.getrandbits(1)}
            q = {m for m in triples if rng.getrandbits(1)}
            inverse_test(r, p, q, rng)
            check_tensors(r, q)
    # First nontrivial consecutive records, dimensions 8 and 9.
    for r in (8, 9):
        for last in (False, True):
            p = {3 << 6} if last and r == 8 else set()
            q = {7, 7 << 3}
            if last and r == 9:
                q.add(7 << 6)
            assert (inverse_test(r, p, q, rng) == bound(r)[0]) == last
    print("Record tests through r=500, Walsh and exterior tests through r=10 passed.")


if __name__ == "__main__":
    main()
