#!/usr/bin/env python3
"""Read the two PARI regular actions and recover named operators in the field bases."""
from pathlib import Path
import gzip
import json

from ms_tables import combine, compose, rational_blocks, restrict, rank


def require(test, label):
    if not test:
        raise ValueError(label)


def check(N, linear, expected):
    path = Path(__file__).resolve().parents[1] / "data/replay" / f"hecke_mod2_{N}.json.gz"
    with gzip.open(path, "rt") as f:
        data = json.load(f)
    primes = data["primes"]
    mats = [[int(x, 16) for x in cols] for cols in data["columns_hex"]]
    size = data["cusp_dim"]
    require(data["level"] == N and size == (373 if N == 4481 else 943), "level and genus")
    require(len(mats) == len(primes) == 12 and
            all(len(M) == size and all(0 <= c < 1 << size for c in M) for M in mats),
            "regular actions")
    require(primes == [2,3,5,7,11,13,17,19,23,29,31,37], "prime order")
    require(all(compose(M, L) == compose(L, M) for i, M in enumerate(mats)
                for L in mats[:i]), "commuting regular matrices")
    eig = [1]
    for p in primes[1:]:
        def polynomial(x):
            return x**3-17*x-8 if N == 4481 else x**3-29*x-44
        eig.append(int(all(polynomial(x) % p for x in range(p))))
    matches = [B for e, B in rational_blocks(mats, size) if list(e) == eig]
    require(len(matches) == 1 and len(matches[0]) == 8, "eight-dimensional primary summand")
    T = {p: restrict(M, matches[0]) for p, M in zip(primes, mats)}
    one = [1 << j for j in range(8)]
    def plus(M, Q):
        return [x ^ y for x, y in zip(M, Q)]
    t, a, b, c = [plus(T[p], one) if eig[primes.index(p)] else T[p] for p in linear]
    words = [one, t, a, b, c, compose(t, t), compose(t, b),
             compose(a, b) if N == 4481 else compose(t, c)]
    def flatten(M):
        return sum(x << (8*j) for j, x in enumerate(M))
    cols = list(map(flatten, words))
    require(rank(cols) == 8, "independent named words")
    lookup = {combine(cols, i): i for i in range(256)}
    values = [lookup[flatten(T[p])] for p in (2, 3, 7, 11, 17, 23)]
    print(f"{N}: T_2,T_3,T_7,T_11,T_17,T_23 in the ordered basis (bit masks): {values}")
    require(values == expected, "named operators")
    law = ([[32,0,64,0], [0,32,128,128], [64,128,0,32], [0,128,32,32]] if N == 4481 else
           [[32,32,64,128], [32,0,192,192], [64,192,0,32], [128,192,32,0]])
    for i, x in enumerate(words[1:]):
        for j, y in enumerate(words[1:]):
            value = lookup[flatten(compose(x, y))]
            require(value == (law[i][j] if max(i, j) < 4 else 0), "multiplication law")
    print(f"PASS {N}: primary dimension eight, named basis and all 49 radical products")


if __name__ == "__main__":
    check(4481, (2, 7, 3, 17), [3, 8, 5, 5, 16, 0])
    check(11321, (2, 7, 11, 23), [3, 0, 5, 8, 33, 16])
