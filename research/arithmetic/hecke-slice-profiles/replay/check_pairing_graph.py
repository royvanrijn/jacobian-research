#!/usr/bin/env python3
"""Check the base point and finite identities in HECKE_PRIME_PAIRING.md.

The PARI replay is for FIRST pairings. Edge variables below are formal.
No distribution or value of a second pairing on two primes is assumed here.
"""
from collections import Counter
from itertools import combinations
from math import comb

from check_selmer_line import check_pairings, gp


BASE = r"""
E=ellinit([1,-1,1,-9,-8]);
A=elltwist(E,-73*239);
P=[4957841435300389/195827490576,45213593463550772905181/86658364439653824];
if(A[1..5]!=[-1,13085,17447,-2587372653,41158845346126],error("model"));
if(!ellisoncurve(A,P)||gcd(A.disc,33)!=1,error("base point or bad reduction"));
if(ellcard(A,3)!=1||ellcard(A,11)!=13,error("reduction orders"));
print("Base point on A with good reduction orders 1 and 13")
"""


def check_identities(k):
    # Bits of a single integer encode a linear combination of all
    # formal singleton and edge values. Equality tests every assignment.
    vertices = [1 << i for i in range(k)]
    pairs = list(combinations(range(k), 2))
    edge = {(1 << i) | (1 << j): 1 << (k+h)
            for h, (i, j) in enumerate(pairs)}
    bits = {}
    for mask in range(1 << k):
        bits[mask] = sum(v for s, v in edge.items() if s & mask == s)
        if mask.bit_count() % 2:
            bits[mask] ^= mask
    for v in vertices:
        for mask in range(1 << k):
            if v & mask:
                continue
            # Compute the derivative from the empty and singleton readings.
            delta = bits[v]
            for w in vertices:
                if mask & w:
                    delta ^= bits[v | w] ^ bits[w] ^ bits[v]
            assert bits[v | mask] ^ bits[mask] == delta
    for i, j, h in combinations(vertices, 3):
        cube = (0, i, j, h, i | j, i | h, j | h, i | j | h)
        for mask in range(1 << k):
            if mask & cube[-1]:
                continue
            total = 0
            for part in cube:
                total ^= bits[mask | part]
            assert not total
    # Image of the triangle map with singleton readings fixed to zero.
    rows = [bits[m] >> k for m in bits if m.bit_count() == 3]
    counts = Counter(tuple((row & g).bit_count() % 2 for row in rows)
                     for g in range(1 << len(edge)))
    assert len(counts) == 1 << comb(k-1, 2)
    assert set(counts.values()) == {1 << (k-1)}
    print(f"k={k}: {len(edge)} free formal edges, {len(counts)} triangle-sum vectors")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(gp(BASE))
    check_pairings()
    for size in range(2, 7):
        check_identities(size)
