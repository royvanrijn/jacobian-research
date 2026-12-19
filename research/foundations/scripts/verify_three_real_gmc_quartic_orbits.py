#!/usr/bin/env python3
"""Exhaustive five-term quartic check in a circular Gaussian frame.

CPython 3.12 and Singular 4.3.2. No external files or random choices.
The accompanying proof explains the lifting argument and all-order step.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, gcd, isqrt, prod
import subprocess

PRIME = 32003
LONG = frozenset(((1, 0, 0), (1, 1, 0), (0, 0, 2), (0, 1, 2), (0, 2, 2)))
SHEAR = ((0, 1, 0), (1, 0, 1), (3, 0, 0))


def charge(s):
    return s[0] - s[1]


def ordered(support):
    # End with the two anchors of extreme charge, or just fix the last
    # coefficient if all charges vanish.
    a = sorted(support, key=lambda s: (charge(s), s[2] % 2, s))
    if charge(a[0]) == charge(a[-1]):
        return tuple(a)
    return tuple(a[1:-1] + [a[0], a[-1]])


def signature(support):
    return tuple((charge(s), s[2] % 2) for s in support)


@lru_cache(None)
def compositions(n, length):
    if length == 1:
        return ((n,),)
    return tuple((j,) + t for j in range(n + 1)
                 for t in compositions(n - j, length - 1))


@lru_cache(None)
def contractions(sig, m):
    q, parity = zip(*sig)
    if len(q) == 1 or q[-1] == q[-2]:
        assert not any(q)
        candidates = compositions(m, len(q))
    else:
        # Last two counts sum to h and have prescribed weighted sum.
        candidates = []
        for v in compositions(m, len(q) - 1):
            h = v[-1]
            r = sum(b * j for b, j in zip(q, v[:-1])) + q[-1] * h
            a, rem = divmod(r, q[-1] - q[-2])
            if rem == 0 and 0 <= a <= h:
                candidates.append(v[:-1] + (a, h-a))
    return tuple(t for t in candidates if sum(i*j for i, j in zip(parity, t)) % 2 == 0)


@lru_cache(None)
def multinomial(t):
    return factorial(sum(t)) // prod(map(factorial, t))


def coefficient(support, t):
    w, z, k = (sum(i*j for i, j in zip(exponents, t)) for exponents in zip(*support))
    assert w == z and k % 2 == 0
    return multinomial(t) * factorial(w) * prod(range(1, k, 2))


def moments(support, bound):
    """Integer polynomials with common monomial and content removed."""
    sig = signature(support)
    free = len(sig) - (1 if len(set(q for q, _ in sig)) == 1 else 2)
    for m in range(1, bound + 1):
        ts = contractions(sig, m)
        if not ts:
            continue
        minima = tuple(map(min, zip(*ts)))[:free]
        coeffs = [coefficient(support, t) for t in ts]
        content = gcd(*coeffs)
        assert content % PRIME
        yield [(c // content, tuple(a-b for a, b in zip(t, minima)))
               for c, t in zip(coeffs, ts)]


def polynomial(terms):
    return '+'.join(str(c) + ''.join(f'*{v}^{j}' for v, j in zip('xyzu', e) if j)
                    for c, e in terms)


def survivors(supports, bound, characteristic):
    """Reject only on an explicit nonzero monomial in a computed basis."""
    keep = []
    for start in range(0, len(supports), 400):
        batch = supports[start:start+400]
        commands = [f'ring R={characteristic},(x,y,z,u),dp;',
                    'option(redSB);ideal I,G;int j,alive;']
        for i, s in enumerate(batch):
            equations = ','.join(map(polynomial, moments(s, bound))) or '0'
            commands += [f'I={equations};G=std(I);alive=1;',
                         'for(j=1;j<=size(G);j++){if(size(G[j])==1){alive=0;break;}};',
                         f'print("@{i}:"+string(alive));']
        run = subprocess.run(['Singular', '-q', '-t', '--no-rc'],
                             input='\n'.join(commands + ['quit;']), text=True,
                             capture_output=True, check=True)
        lines = run.stdout.splitlines()
        if run.stderr or len(lines) != len(batch):
            raise RuntimeError((run.stderr[:500], run.stdout[:500]))
        for i, line in enumerate(lines):
            if line == f'@{i}:1':
                keep.append(batch[i])
            elif line != f'@{i}:0':
                raise RuntimeError(line)
    return keep


def rank(matrix, modulus):
    pivots = {}
    for row in matrix:
        for i in range(len(row)):
            a = row[i]
            if not a:
                continue
            if i not in pivots:
                if modulus:
                    inv = pow(a, -1, modulus)
                    pivots[i] = [x*inv % modulus for x in row]
                else:
                    pivots[i] = [x/a for x in row]
                break
            row = [x-a*y for x, y in zip(row, pivots[i])]
            if modulus:
                row = [x % modulus for x in row]
    return len(pivots)


def local_ranks(s):
    # Coefficients of Z and WT are one. Translate W^3 to -1/2 + x.
    order = SHEAR[2:] + tuple(t for t in s if t not in SHEAR) + SHEAR[:2]
    assert len(order) == 5 and set(order) == set(s)
    equations = []
    for poly in moments(order, 16):
        jet = Counter()
        for c, (a, b, d) in poly:
            for j in range(min(a, 3-b-d) + 1):
                jet[j, b, d] += c * comb(a, j) * Fraction(-1, 2)**(a-j)
        equations.append(jet)
    mon = [v for k in range(4) for v in compositions(k, 3)]
    rows = [[Fraction(f.get(tuple(a-b for a, b in zip(v, u)), 0)) for v in mon]
            for f in equations for u in mon]
    mod = [[x.numerator * pow(x.denominator, -1, PRIME) % PRIME for x in r] for r in rows]
    assert (len(mon), sum(sum(v) <= 2 for v in mon)) == (20, 10)
    r = rank(rows, 0)
    assert r == rank(mod, PRIME)
    assert rank([row[:10] for row in rows], 0) == r - 10
    return r


def check_rows():
    # Compare elimination of the two anchor counts with a direct enumeration.
    for s in [ordered(LONG), ordered(SHEAR), ordered(((0, 0, 3), (0, 0, 4))),
              ordered(((0, 1, 2), (0, 1, 1), (0, 1, 3), (0, 1, 0), (4, 0, 0)))]:
        for m in range(1, 13):
            direct = [t for t in compositions(m, len(s))
                      if sum(n*charge(u) for n, u in zip(t, s)) == 0
                      and sum(n*u[2] for n, u in zip(t, s)) % 2 == 0]
            assert sorted(contractions(signature(s), m)) == direct


def control_cases():
    # Keep every column, even when the previous pivot changed that entry.
    # An additional row with a factor PRIME tests a genuine rank drop.
    matrix = [[1, 1, 1], [1, 1, 2], [0, PRIME, 0]]
    assert rank([[Fraction(x) for x in r] for r in matrix], 0) == 3
    assert rank([[x % PRIME for x in r] for r in matrix], PRIME) == 2
    # Compute raw moments on signed test inputs, including a changed
    # cubic coefficient that violates the shear relation at order four.
    sig = signature(SHEAR)
    for b in (Fraction(-1, 2), Fraction(-1, 3)):
        raw = sum(coefficient(SHEAR, t)*b**t[2] for t in contractions(sig, 4))
        assert raw == 12+24*b and (raw == 0) == (b == Fraction(-1, 2))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert all(PRIME % r for r in range(2, isqrt(PRIME)+1))
    check_rows()
    control_cases()
    mons = sorted((i, j, k) for i in range(5) for j in range(5-i) for k in range(5-i-j))
    neutral = [s for s in mons if not charge(s)]
    smaller = [ordered(t) for n in range(1, 5) for t in combinations(neutral, n)]
    assert len(smaller) == 255 and not survivors(smaller, 8, 0)
    raw = reps = sided = single = 0
    active = []
    for s in combinations(mons, 5):
        if max(map(sum, s)) < 4:
            continue
        raw += 1
        if s > tuple(sorted((b, a, k) for a, b, k in s)):
            continue
        reps += 1
        q = list(map(charge, s))
        if (min(q) >= 0 or max(q) <= 0) and any(q):
            sided += 1
            continue
        t = ordered(s)
        sig = signature(t)
        if any(len(contractions(sig, m)) == 1 for m in range(1, 11)):
            single += 1
            continue
        active.append(t)
    print("raw, representatives, one sign with possible zeros, single, active",
          raw, reps, sided, single, len(active), flush=True)
    assert (raw, reps, sided, single, len(active)) == (309128, 155388, 24927, 91353, 39108)
    live = survivors(active, 8, 0)
    assert len(live) == 688
    live.remove(ordered((j, i, k) for i, j, k in LONG))
    assert all(all(map(charge, s)) for s in live)
    faces = sorted({ordered(t) for s in live for n in range(2, 6)
                    for t in combinations(s, n) if min(map(charge,t)) < 0 < max(map(charge,t))})
    assert Counter(map(len, faces)) == {2: 98, 3: 387, 4: 686, 5: 687}
    for cutoff, counts in [(12, {3: 11, 4: 39, 5: 125}), (16, {3: 1, 4: 4, 5: 21}),
                           (20, {3: 1, 4: 2}), (24, {3: 1})]:
        faces = survivors(faces, cutoff, PRIME)
        print("surviving subsets through order", cutoff, Counter(map(len, faces)), flush=True)
        assert Counter(map(len, faces)) == counts
    assert faces == [ordered(SHEAR)]
    hits = [s for s in live if set(SHEAR) <= set(s)]
    assert len(hits) == 13
    ranks = Counter(map(local_ranks, hits))
    assert ranks == {20: 4, 19: 4, 18: 4, 17: 1}
    print("PASS 13 local rank checks", ranks)
    print("Only the reflected Long support remains among mixed signs or all-zero charges.")


if __name__ == '__main__':
    main()
