"""Exact finite checks for ZHENG_PERIODS.md, using only the standard library."""

from collections import Counter
from fractions import Fraction as Q
from math import prod

# d, gamma, lambda, A and B numerators (denominators gamma[0], -gamma[1]),
# floor(10^18 F_{0,0}(t_11)).
PENCILS = (
    (4, (27, -36, 12, -4, 1), (-5, 7, -2, 1, 0),
     (-5, -4, -2, -1, 0, 1, 2, 4, 5, 7, 8, 9, 10, 11, 13, 14, 16, 17, 18, 19, 20),
     (-5, -2, -1, 1, 2, 5, 7, 9, 10, 11, 13, 14, 17, 18, 19, 22, 23, 25, 26, 27, 29),
     1006987421019791385),
    (3, (32, -48, 24, -12, 6, -3, 1), (-7, 11, -5, 3, -1, 1, 0),
     (-7, -5, -4, -3, -1, 0, 1, 3, 4, 5, 7, 9, 11, 12, 13, 15, 16, 17, 19, 20, 21, 23),
     (-7, -5, -4, -1, 1, 4, 5, 7, 11, 13, 16, 17, 19, 20, 23, 25, 28, 29, 31, 32, 35, 37),
     1008360100910297491),
)


def check_pencil(d, gamma, lam, nums_a, nums_b, lower):
    n, rank, c = (4, 21, Q(27, 256)**7) if d == 4 else (6, 22, Q(4, 27)**11)
    assert len(gamma) == len(lam) == n + 1
    assert (gamma[-1], lam[-1]) == (1, 0)
    for row, value in ((gamma, 0), (lam, 1)):
        left = [d] + [1]*(n-1)
        right = [d-1]*(n-1) + [d]
        assert all(left[i]*row[i] + right[i]*row[i+1] == value for i in range(n))
    assert sum(gamma) == 0 and sum(lam) == (n-2)//2
    assert prod(Q(g)**g for g in gamma) == (-1)**(gamma[0]+1)*c

    plus, minus = Counter(), Counter()
    for g, w in zip(gamma, lam):
        for j in range(abs(g)):
            if g > 0:
                plus[Q(w+j, g)] += 1
            else:
                minus[1+Q(w+j, g)] += 1
    a = sorted((plus-minus).elements())
    b = sorted((minus-plus).elements())
    assert a == [Q(x, gamma[0]) for x in nums_a]
    assert b == [Q(x, -gamma[1]) for x in nums_b]
    wrong = Counter({x-1: count for x, count in minus.items()})
    assert sorted((plus-wrong).elements()) != a
    assert len(a) == len(b) == rank and 0 in a
    assert len({x % 1 for x in a+b}) == 2*rank
    assert sum(b)-sum(a) == Q(3, 2)
    assert 1+min(a) > max(a+b)
    assert all(x < y for x, y in zip(a, b))

    t = Q(12*11**2, (11**2+3)**2)
    assert t == Q(363, 3844)
    total = term = Q(1)
    for m in range(1, 21):
        term *= t*prod((m-y)/(m-x) for x, y in zip(a, b))
        total += term
    scale = 10**18
    assert Q(lower, scale) < total < total + term*t/(1-t) < Q(lower+1, scale)
    count = sum(rank-i for i in range(1, rank))
    print(f"d={d}: order {rank}, {rank-2} ratios, {count} entries, floor(10^18 F)={lower}")
    return rank-2, count


def check_curve():
    a1, a2, a3, a4, a6 = 1, -1, 1, -9, -8
    b2, b4, b6 = a1*a1+4*a2, 2*a4+a1*a3, a3*a3+4*a6
    b8 = Q(b2*b6-b4*b4, 4)
    disc = -b2**2*b8-8*b4**3-27*b6**2+9*b2*b4*b6
    assert (disc, b2**2-24*b4) == (-431, 417)
    for p, expected in ((5, -3), (7, 2)):
        trace = p - sum((y*y+a1*x*y+a3*y-x**3-a2*x*x-a4*x-a6) % p == 0
                        for x in range(p) for y in range(p))
        assert trace == expected and trace % p
        assert (trace**2-4*p) % 9 == (7 if p == 5 else 3)
    print("E: discriminant -431, c4=417, traces -3 and 2")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    assert tuple(map(sum, zip(*(check_pencil(*p) for p in PENCILS)))) == (39, 441)
    check_curve()
