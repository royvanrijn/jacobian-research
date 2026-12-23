"""Finite algebra controls for the 431 lifting law. Run without -O."""
from fractions import Fraction
from itertools import combinations
from math import comb
from random import Random

from check_exact_sixteen import gaussian, masks, rank


def sets(n, a):
    return [sum(1 << i for i in v) for v in combinations(range(n), a)]


def bier():
    # Build actual up-inclusions on the full sets, not just their diagonal.
    bases = maps = 0
    for n in range(13):
        for a in range(n // 2 + 1):
            level = sets(n, a)
            index = [sum(1 << i for i in v)
                     for b in range(a + 1) for v in combinations(range(n), b)
                     if all(i >= 2*j + 1 for j, i in enumerate(v))]
            assert len(index) == len(level)
            cols = [sum(1 << j for j, y in enumerate(level) if x & y == x)
                    for x in index]
            assert rank(cols) == len(level)
            bases += 1
            for z in range(a+1, n//2 + 1):
                target = sets(n, z)
                up = [sum(1 << j for j, y in enumerate(target) if x & y == x)
                      for x in level]
                for x, v in zip(index, cols):
                    out = 0
                    while v:
                        bit = v & -v
                        out ^= up[bit.bit_length()-1]
                        v -= bit
                    bit = comb(z-x.bit_count(), z-a) % 2
                    assert out == bit * sum(1 << j for j, y in enumerate(target)
                                            if x & y == x)
                    maps += 1
    return bases, maps


def transform(a, sign):
    # sign +1 evaluates a squarefree polynomial, -1 recovers coefficients.
    a = list(a)
    for i in range(len(a).bit_length()-1):
        bit = 1 << i
        for j in range(len(a)):
            if j & bit:
                a[j] += sign * a[j ^ bit]
    return a


def lifts():
    rng = Random(431)
    total = checks = 0
    for n in (6, 8, 10):
        for _ in range(12):
            values = transform([0] + [rng.randrange(64) << max(0, x.bit_count()-2)
                                      for x in range(1, 1 << n)], 1)
            for m in range(1, 9):
                lift = [comb(v, m) for v in values]
                co = transform(lift, -1)
                for x, b in enumerate(co):
                    assert b % (1 << max(0, x.bit_count()-2*m)) == 0
                    checks += 1
                for s in range(max(3, 2*m), 7):
                    # A term used to remove ambiguity, tested on all points.
                    mask = rng.randrange(1 << n)
                    while mask.bit_count() > s-2*m:
                        mask &= mask-1
                    for y, v in enumerate(values):
                        w = v + ((lift[y] << (s-2)) if y & mask == mask else 0)
                        assert v % 32 == w % 32 or (v & -v) == (w & -w)
                    total += 1
    return checks, total


def fibres():
    rng = Random(431)
    checks = 0
    for n, t in ((10, 3), (12, 4)):
        for _ in range(3):
            values = transform([0] + [(2*rng.randrange(4) if x.bit_count() <= 3
                                       else 4*rng.randrange(2) if x.bit_count() == 4
                                       else 0) for x in range(1, 1 << n)], 1)
            for x in range(1 << n):
                values[x] += sum(x >> i & 3 == 3 for i in range(0, n, 2))
            z = sum(1 << x for x, v in enumerate(values) if v % (1 << (t-2)) == 0)
            coord = [sum(1 << x for x in range(1 << n) if x >> i & 1)
                     for i in range(n)]
            cols = {0: z}
            for mask in masks(n, t):
                cols[mask] = cols[mask & (mask-1)] & coord[(mask & -mask).bit_length()-1]
            for b in (t-1, t):
                for i in range(3):
                    inside = cols[sum(1 << ((i+2*h) % n) for h in range(b))]
                    for s in (t-1, t):
                        rows = [v for a, v in cols.items() if a.bit_count() <= s]
                        loss = rank(rows)-rank(v & ~inside for v in rows)
                        assert loss == rank(v & inside for a, v in cols.items()
                                            if a.bit_count() <= s-b)
                        checks += 1
    return checks


def odd_cosets():
    counts = []
    for t in (3, 4):
        n = (1 << t)-2
        # The integral lift S=sum x_{2i} x_{2i+1}.
        mod = 1 << (t-2)
        z = hits = 0
        for x in range(1 << n):
            v = sum(x >> i & 3 == 3 for i in range(0, n, 2))
            z += int(v % mod == 0) << x
            hits += v % (2*mod) == mod
        assert hits & 1
        coords = [sum(1 << x for x in range(1 << n) if x >> i & 1)
                  for i in range(n)]
        for a in [0, *masks(n, t)]:
            v = z
            while a:
                v &= coords[(a & -a).bit_length()-1]
                a &= a-1
            assert v.bit_count() % 2 == 0
        counts.append((t, z.bit_count(), hits))
    return counts


def graph_trials():
    # The same two private blocks for two graphs. Run through every
    # difference map, including the zero map and singular differences.
    tests = 0
    for d in range(1, 4):
        k = 1 << d
        words = list(range(k))
        coord = [sum(1 << x for x in words if x >> i & 1) for i in range(d)]
        graph = [c | (c << k) for c in coord]
        for matrix in range(1 << (d*d)):
            cols = [(matrix >> (i*d)) & (k-1) for i in range(d)]
            overlap = d-rank(cols)
            # Set the first linear map to identity and the second to I + matrix.
            common = [coord[i] | (sum(1 << x for x in words
                                       if ((x & a).bit_count() ^ (x >> i)) & 1) << k)
                      for i, a in enumerate(cols)]
            all_cols = common + graph + graph
            vectors = []
            for t in range(2, 6):
                for indices in combinations(range(3*d), t):
                    if indices[-1] < 2*d or not any(d <= i < 2*d for i in indices):
                        continue
                    v = (1 << (2*k))-1
                    for i in indices:
                        v &= all_cols[i]
                    vectors.append(v)
                r = rank(vectors)
                target = sum(2*comb(d, a)-comb(overlap, a) for a in range(1, t+1))
                if t == 2 and overlap < d:
                    assert r < target  # no freedom to separate the two graphs
                if t >= 3:
                    assert r == target
                tests += 1
    return tests


def threshold(j, n, d):
    def g(b):
        return sum((j - max(2, a) + 1)*comb(b, a) for a in range(1, j+1))
    assert d*(n-d) == g(d)
    if j == 4:
        assert 24*n == d**3 + 2*d*d + 47*d + 46
    spaces = gaussian(n, d)
    parts = [gaussian(d, a)*gaussian(n-d, d-a)*2**((d-a)**2) for a in range(d+1)]
    assert sum(parts) == spaces
    mean = Fraction(spaces, 1 << g(d))
    rel = Fraction(sum(parts[a] << g(a) for a in range(d)), spaces)
    return f"{float(mean):.9f}", f"{float(rel):.9f}"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print("graph trial ranks", graph_trials())
    print("Bier bases and columns", bier())
    print("binomial coefficients and carry changes", lifts())
    print("fibre rank tests", fibres())
    print("height, survivors, stops", odd_cosets())
    print("j n d mean relative_second_factorial_moment (uniform model)")
    for args in ((3, 20, 7), (4, 19, 5), (4, 34, 7), (4, 89, 11),
                 (5, 36, 6), (6, 69, 7), (7, 134, 8), (8, 263, 9)):
        print(*args, *threshold(*args))
