"""Greedy prime columns on the first eleven rows of the 431 graph."""
import json
import sys
from itertools import combinations
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] /
                       "arithmetic/hecke-slice-profiles/replay"))
from check_selmer_line import COMMON, LOCAL_TESTS, gp

K = 11
Q = 1 << K
RECTANGLE = r"""
{
  my(P=List(),Q=List());
  forprime(p=3,60000,
    if(kronecker(p,431)==-1,
      if(p%4==1 && #P<11,listput(P,p));
      if(p%4==3 && #Q<1331,listput(Q,p))));
  require(#P==11 && #Q==1331,"prefix sizes");
  print(Vec(P)); print(Vec(Q));
  my(X=apply(vertex,Vec(P)),Y=apply(vertex,Vec(Q)),Z=v->v[3]*u^v[4][2]);
  print(vector(#Q,j,sum(i=1,#P,
    my(b=localbit(Y[j],Z(X[i]),0));
    require(b==localbit(X[i],Z(Y[j]),0),"graph symmetry");
    2^(i-1)*b)))
}
"""


def rank(columns):
    pivots = {}
    for x in columns:
        while x:
            j = x.bit_length()
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots)


def walsh(values):
    step = 1
    while step < len(values):
        for start in range(0, len(values), 2 * step):
            for i in range(start, start + step):
                x, y = values[i], values[i + step]
                values[i], values[i + step] = x + y, x - y
        step *= 2


def scores(chosen):
    """Count all remaining pairs and the number hit by each candidate."""
    coefficients = [0] * Q
    for u in range(1, Q):
        ones, zeros = [], []
        for g in chosen:
            (ones if (u & g).bit_count() % 2 else zeros).append(g)
        degree = (Q >> rank(ones)) - 1 - (not ones)
        sums = (Q >> rank(zeros)) - 2
        coefficients[0] += degree
        coefficients[u] = sums - 2 * degree
    total = coefficients[0] // 2
    walsh(coefficients)
    assert all(0 <= x <= 8 * total and x % 8 == 0 for x in coefficients)
    return total, [x // 8 for x in coefficients]


# Common denominator of p and r in the proof.
DEN = 400 * K
P = 200 * K - 2
R = 300 * K + 3


def tails(n):
    """Integer numerators for strict lower tails, denominator DEN**n."""
    f = [0]
    for j in range(n + 1):
        f.append(f[-1] + comb(n, j) * P**j * (DEN - P)**(n - j))
    assert f[-1] == DEN**n
    return f


def gains(weights, hits, d, remaining):
    """Score reduction from a hit or weight increment, scaled by DEN**remaining."""
    f = tails(remaining)

    def gain(x):
        j = d - x
        return f[j] - f[j - 1] if 1 <= j < len(f) else 0

    terms = [0] + [gain(x) for x in weights[1:]]
    total = sum(terms)
    walsh(terms)
    return [h * R**remaining + 3 * ((total - t) // 2) for h, t in zip(hits, terms)]


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the prime example")
    rows, primes, pool = map(json.loads, gp(COMMON + LOCAL_TESTS + RECTANGLE).splitlines())
    assert rows == [13, 17, 37, 73, 89, 101, 113, 137, 181, 193, 233]
    assert len(primes) == len(pool) == K**3 and primes[-1] == 51971
    assert all(0 <= c < Q for c in pool)
    m = next(j for j in range(5 * K + 1) if 4**j >= 2**(2 * K - 1) * 3**j) - 3
    d = max(j for j, f in enumerate(tails(m)) if Q * f * K <= DEN**m)
    assert (m, d) == (48, 11)
    chosen, labels, changes = [], [], []
    weights = [0] * Q
    previous = 3 * DEN**m
    for remaining in range(m, -1, -1):
        total, hits = scores(chosen)
        assert total == (Q - 1) * (Q - 2) // 2 - sum(changes)
        f = tails(remaining)
        score = total * R**remaining + 3 * sum(
            f[min(remaining + 1, max(d - x, 0))] for x in weights[1:])
        assert score <= previous and score < 3 * DEN**remaining
        if not total and min(weights[1:]) >= d:
            break
        assert remaining
        previous = score // DEN
        values = gains(weights, hits, d, remaining - 1)
        j = max((i for i in range(len(pool)) if primes[i] not in labels),
                key=lambda i: values[pool[i]])
        g = pool[j]
        changes.append(hits[g])
        chosen.append(g)
        labels.append(primes[j])
        for u in range(Q):
            weights[u] += (u & g).bit_count() % 2
    assert len(chosen) == 37 and rank(chosen) == K
    words = [sum(((u & c).bit_count() % 2) << j for j, c in enumerate(chosen))
             for u in range(1, Q)]
    assert len(set(words)) == Q - 1 and min(x.bit_count() for x in words) == 11
    first = [0] * len(chosen)
    overlap = len(chosen)
    for x, y in combinations(words, 2):
        hit = x & y
        assert hit
        first[(hit & -hit).bit_length() - 1] += 1
        overlap = min(overlap, hit.bit_count())
    assert first == changes and overlap == 1
    print("Selected primes", labels)
    print("Columns", chosen)
    print("Length 37, dimension 11, distance 11, minimum intersection 1")


if __name__ == "__main__":
    main()
