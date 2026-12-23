#!/usr/bin/env python3
"""Exact finite controls for HECKE_SPARSE_BASIS.md, Python 3.10+.

Binary quadratic forms, not sampled primes. Only the displayed normal
approximation and decimal formatting use floating point.
"""
from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import erf, factorial, isqrt, prod, sqrt

from check_selmer_origin import at, bit, forms, polar


def extend(counts, i, labels):
    """Add one coordinate. State = (polar rank, full Gauss sum)."""
    out = Counter()
    for (r, w), count in counts.items():
        assert r % 2 == 0 and 0 <= r <= i
        size, amp = 1 << r, 1 << (i-r//2)
        assert w in (0, amp, -amp)
        plus = (size + (1 << (r//2)))//2
        for sign in labels:
            # Walsh support is a coset of the polar image.
            for val, many in [(amp, plus), (-amp, size-plus)]:
                if many:
                    out[r if w else r+2, w+sign*val] += count*many
            if not w:
                out[r, 0] += count*size
            rest = (1 << i) - size*(1 if w else 2)
            assert rest >= 0
            if rest:
                out[r+2, w] += count*rest
    assert sum(out.values()) == (1 << i)*len(labels)*sum(counts.values())
    return out


def distribution(d, label=None):
    counts = Counter({(0, 1): 1})
    for i in range(d):
        signs = (1, -1) if label is None else (1-2*bit((label >> i) & 1),)
        counts = extend(counts, i, signs)
    return counts


def direct(d):
    # Independently tabulate every quadratic and every singleton assignment.
    count = [Counter() for _ in range(1 << d)]
    all_forms = Counter()
    for q in forms(d):
        rad = sum(all(not polar(q, x, 1 << i) for i in range(d))
                  for x in range(1 << d))
        assert rad & (rad-1) == 0
        key = (d+1-rad.bit_length(), (1 << d)-2*q.bit_count())
        label = sum(at(q, 1 << i) << i for i in range(d))
        count[label][key] += 1
        all_forms[key] += 1
    assert all(distribution(d, label) == c for label, c in enumerate(count))
    assert distribution(d) == all_forms
    return sum(all_forms.values())


def hidden():
    # One hidden nonzero vector in an external plane. Use all matrices
    # to the 3-dimensional block and all choices of the block polar part.
    d = 3
    qs = forms(d)
    zero = distribution(d, 0)
    N = (1 << d)-1
    cov = Counter()
    for rows in product(range(1 << d), repeat=2):
        tags = [0, rows[0], rows[1], rows[0] ^ rows[1]]
        for q in qs:
            scores = [sum((-1)**(at(q, x) ^ bit(x & v)) for x in range(1, N+1))
                      for v in tags]
            for i, j in product(range(4), repeat=2):
                cov[i, j] += scores[i]*scores[j]
        for tag in tags[1:]:
            law = Counter()
            for q in qs[tag::1 << d]:
                twisted = q ^ qs[tag]
                rad = sum(all(not polar(q, x, 1 << i) for i in range(d))
                          for x in range(N+1))
                law[d+1-rad.bit_length(), N+1-2*twisted.bit_count()] += 1
            assert law == zero
    for i, j in product(range(4), repeat=2):
        assert cov[i, j] == (i == j)*N*len(qs)*(N+1)**2


def weights(d):
    p, q = distribution(d, 0), distribution(d)
    assert set(p) <= set(q)
    pairs = [(p[key] << d, q[key]) for key in q]
    total = sum(v for u, v in pairs)
    assert sum(u for u, v in pairs) == total
    return pairs, total


def halves(pairs, n):
    # Multinomial compression of ordered tuples of n independent blocks.
    for h in combinations_with_replacement(range(len(pairs)), n):
        mult = factorial(n)//prod(factorial(i) for i in Counter(h).values())
        yield (mult*prod(pairs[i][0] for i in h), mult*prod(pairs[i][1] for i in h))


def distance(d, n):
    pairs, den = weights(d)
    left = list(halves(pairs, n//2))
    left.sort(key=lambda t: Fraction(*t))
    ratios = [Fraction(*t) for t in left]
    pp, qq = [0], [0]
    for p, q in left[::-1]:
        pp.append(pp[-1]+p)
        qq.append(qq[-1]+q)
    assert pp[-1] == qq[-1] == den**(n//2)
    diff = 0
    for p, q in halves(pairs, n-n//2):
        if p:
            more = len(left)-bisect_right(ratios, Fraction(q, p))
            diff += pp[more]*p - qq[more]*q
    return Fraction(diff, den**n)


def affinity_bounds(d, n):
    # Enclose the n-fold Hellinger affinity on a dyadic mesh.
    pairs, den = weights(d)
    scale = 1 << (d+80)
    roots = sum(isqrt(p*q*scale**2) for p, q in pairs)
    lo, hi = roots//den, (roots+len(pairs)+den-1)//den
    a = b = scale
    while n:
        if n & 1:
            a = (a*lo)//scale
            b = (b*hi+scale-1)//scale
        lo, hi = lo**2//scale, (hi**2+scale-1)//scale
        n >>= 1
    assert 0 < a <= b <= scale and (b-a)*(10**15) < scale
    return Fraction(a, scale), Fraction(b, scale)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print("Forms by direct enumeration", [direct(i) for i in range(6)])
    hidden()
    assert distance(1, 1) == Fraction(1, 2)
    assert distance(2, 1) == Fraction(1, 2)
    for d, n in [(2, 3), (3, 4), (4, 4)]:
        pairs, den = weights(d)
        raw = sum(abs(prod(u)-prod(v)) for tup in product(pairs, repeat=n)
                  for u, v in [zip(*tup)])
        assert distance(d, n) == Fraction(raw, 2*den**n)
    print("width, blocks, V, TV, normal, affinity")
    for d in [4, 6, 8, 9, 10, 12, 16, 24, 32, 48, 64]:
        n = ((1 << d)-1 + d*d//2)//(d*d)
        V = n*d*d/((1 << d)-1)
        tv = float(distance(d, n)) if d <= 10 else None
        pred = erf(sqrt(V/8))
        low, high = affinity_bounds(d, n)
        if tv is not None:
            assert 1-float(high) <= tv <= sqrt(1-float(low)**2)
        print(d, n, f"{V:.6f}", "-" if tv is None else f"{tv:.6f}",
              f"{pred:.6f}", f"{float(low):.9f}")
