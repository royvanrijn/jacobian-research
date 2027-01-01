"""Exact finite checks for ARITHMETIC_INTERLACE.md. The optional --example needs Sage and g++."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb, factorial, prod


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            if x.bit_length() in pivots:
                x ^= pivots[x.bit_length()]
            else:
                pivots[x.bit_length()] = x
                break
    return len(pivots)


@cache
def nonsingular(n):
    assert n >= 0 and n % 2 == 0
    return prod((1 - F(1, 2**k) for k in range(1, n, 2)), start=F(1))


@cache
def extend(a, d):
    if d > a:
        return F(0)
    return nonsingular(a-d) * prod(1 - F(2**i, 2**a) for i in range(d))


def moments(m):
    """First and second raw moments of the *number* of successes."""
    one = sum(comb(m, i)*nonsingular(i) for i in range(0, m+1, 2))
    two = F(0)
    law = {0: F(1)}
    for h in range(m+1):
        for a in range(h % 2, m-h+1, 2):
            for c in range(h % 2, m-h-a+1, 2):
                count = comb(m, h)*comb(m-h, a)*comb(m-h-a, c)
                two += count * sum(w*extend(a, d)*extend(c, d) for d, w in law.items())
        new = Counter()
        for d, w in law.items():
            new[d+1] += w / 2**d
            if d:
                new[d-1] += w*(1 - F(1, 2**d))
        law = new
    return one, two


@cache
def partitions(m, r):
    if not m or not r:
        return int(m == r)
    return partitions(m-1, r-1) + r*partitions(m-1, r)


def extremal_count(m, r):
    cores = 1 if r < 3 else factorial(r-1)//2 * ((2**r - (-1)**r)//3)
    return cores * (partitions(m, r) + (partitions(m, 6) if r == 5 else 0))


def walsh_check(m, edges, values):
    """Compare every kernel-size Fourier coefficient to the plane formula."""
    step = 1
    while step < len(values):
        for start in range(0, len(values), 2*step):
            for j in range(start, start+step):
                x, y = values[j], values[j+step]
                values[j], values[j+step] = x+y, x-y
        step *= 2
    for mask, w in enumerate(values):
        if not mask:
            predicted = 3 - 2*F(3**m+1, 4**m)
        else:
            rows = adjacency(m, edges, mask)
            s = sum(bool(x) for x in rows)
            predicted = 6*F(3**(m-s)+(-1)**s, 4**m) if rank(rows) == 2 else 0
        assert w == predicted * (1 << (m-1)) * len(values)


def adjacency(m, edges, mask):
    rows = [0]*m
    for k, (i, j) in enumerate(edges):
        if mask >> k & 1:
            rows[i] |= 1 << j
            rows[j] |= 1 << i
    return rows


def graphs(m):
    edges = list(combinations(range(m), 2))
    labels = [tuple(i for i in range(m) if t >> i & 1) for t in range(2**m)]
    number = 2**len(edges)
    histogram, maxima = Counter(), Counter()
    kernel_sizes = []
    for mask in range(number):
        rows = adjacency(m, edges, mask)
        d = [len(indices) - rank(rows[i] & t for i in indices)
             for t, indices in enumerate(labels)]
        matching = [1]
        for t in range(1, 2**m):
            i, *others = labels[t]
            matching.append(sum(matching[t ^ (1 << i) ^ (1 << j)]
                                for j in others if rows[i] >> j & 1) % 2)
        assert matching == [int(x == 0) for x in d]
        r = rank(x ^ (1 << i) for i, x in enumerate(rows))
        n = d.count(0)
        histogram[n] += 1
        kernel_sizes.append(sum(1 << x for x in d if not x % 2))
        unit = 2**(m-r)
        bound = unit*((2**r-(-1)**r)//3)
        if max(d) <= 2:
            assert n == bound
            maxima[r] += 1
        else:
            assert n <= bound-unit
        assert (3*n > 2**m) == (max(d) <= 2 and r % 2 == 1)
        if 4*n > 3*2**(m-1):
            assert mask == number-1
    assert maxima == {r: extremal_count(m, r) for r in range(1, m+1)}
    if m == 4:
        assert [histogram[i] for i in range(1, 9)] == [1, 6, 12, 11, 15, 18, 0, 1]
    raw = tuple(F(sum(n**k*w for n, w in histogram.items()), number) for k in (1, 2))
    assert raw == moments(m)
    walsh_check(m, edges, kernel_sizes)
    print(f"m={m} graphs={number} extremal={sum(maxima.values())} moments={raw}")


def small_fields(m):
    """H/2 modulo two, varying every possible off-diagonal translation."""
    edges = list(combinations(range(m), 2))
    inertia = [1 << i for i in range(m-1)] + [(1 << (m-1))-1]
    reps = [(i, s) for i, g in enumerate(inertia)
            for s in range(2**(m-1)) if s < (s ^ g)]
    choices = 1 if m == 3 else 2**len(edges)
    for bits in range(choices):
        rows = []
        for i, s in reps:
            row = 0
            for k, (j, t) in enumerate(reps):
                if i == j:
                    continue
                a, b = inertia[i], inertia[j]
                inside = (s ^ t) in {0, a, b, a ^ b}
                shift = bits >> edges.index(tuple(sorted((i, j)))) & 1
                if inside ^ shift:
                    row |= 1 << k
            rows.append(row)
        assert rank(rows) == {3: 2, 4: 6}[m]
    print(f"m={m} binary relation checks={choices}")


def example():
    from sage.all import ZZ
    from check_code_theta import direct_counts
    from check_theta_three_cycles import CORE, indices

    q = 7691
    assert q % 4 == 3 and ZZ(q).is_prime(proof=True)
    assert all((x**3-x-8) % q for x in range(q))
    assert CORE == (13, 181, 241, 653)
    targets = indices(CORE, q)[:6]
    coeff = direct_counts(targets)
    row = [coeff[n] for n in targets]
    assert row == [-60, -60, -4, -108, 212, -4]
    assert all(x % 8 == 4 for x in row)
    print(q, row)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for size in range(1, 7):
        graphs(size)
    for size in (3, 4):
        small_fields(size)
    if args.example:
        example()
