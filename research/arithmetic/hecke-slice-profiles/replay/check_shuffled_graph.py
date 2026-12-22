#!/usr/bin/env python3
"""Exact finite checks for HECKE_SHUFFLED_GRAPH.md.

No arithmetic pairing values are used. Check the Pearson/Walsh identity,
the averaged likelihood, and its overlap decomposition for a hidden triple.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb

from check_growing_pairings import rank


def triple_check(n):
    vertices = range(n)
    pairs = list(combinations(vertices, 2))
    edge = {(i, j): 1 << k for k, (i, j) in enumerate(pairs)}
    edge.update({(j, i): val for (i, j), val in list(edge.items())})
    triples = list(combinations(vertices, 3))
    outside = n - 3
    # Alternative conditional on I: the three signs multiply to +1
    # at each outside column. Internal and outside edges are fair.
    rows = {t: [sum(edge[i, v] for i in t) for v in vertices if v not in t]
            for t in triples}
    size = 1 << len(pairs)
    histogram = Counter()
    degree = Counter()
    correlation = Counter()
    for graph in range(size):
        hits = 0
        for t, equations in rows.items():
            hits += all((graph & row).bit_count() % 2 == 0 for row in equations)
        histogram[hits] += 1
        # The first triple suffices: the loop contains every relabelling.
        counts = [0] * 8
        for v in range(3, n):
            counts[sum(1 << i for i in range(3) if graph & edge[i, v])] += 1
        transforms = [sum((-1)**((u & z).bit_count() % 2) * counts[z]
                          for z in range(8)) for u in range(1, 8)]
        assert sum(b*b for b in transforms) == 8*sum(c*c for c in counts) - outside**2
        if transforms[-1] == outside:
            degree[transforms[0]] += 1
            correlation[transforms[2]] += 1
    normal = 1 << outside
    assert degree == correlation == Counter({
        outside - 2*i: comb(outside, i) * (size // normal**2)
        for i in range(outside+1)})
    # Z = (# matching triples) * 2^(n-3) / binom(n,3)
    assert sum(count * normal * freq for count, freq in histogram.items()) == size*len(triples)
    moment = Fraction(sum((count*normal)**2 * freq for count, freq in histogram.items()),
                      size*len(triples)**2)
    tv = Fraction(sum(abs(count*normal-len(triples))*freq
                      for count, freq in histogram.items()), 2*size*len(triples))
    # Independently integrate two conditional likelihoods by binary rank.
    by_overlap = {}
    for u in triples:
        for v in triples:
            joint = 1 << (2*outside - rank(rows[u] + rows[v]))
            s = len(set(u) & set(v))
            assert by_overlap.setdefault(s, joint) == joint
    assert moment == Fraction(sum(comb(3, s)*comb(outside, 3-s)*val
                                  for s, val in by_overlap.items()), len(triples))
    print(f"n={n}: graphs={size}, TV={tv}, E[Z^2]={moment}, "
          f"overlap products={sorted(by_overlap.items())}")
    return tv, moment


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for n in range(4, 7):
        triple_check(n)
