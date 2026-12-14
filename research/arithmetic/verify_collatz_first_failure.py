"""Exact tests for Collatz deadline failures. Run with Python 3 and assertions on."""
from collections import Counter
from fractions import Fraction as F
from math import gcd
from verify_collatz_terminal_excess import check_deadlines, linear

BASE = 20 * 2**58
A = F(29, 90)
C = F(152, 1000)
H = 10_370_000_000
U = 2_670_000_000
Q, P = 630138897, 397573379


def step(x):
    return (3*x+1)//2 if x % 2 else x//2


def small():
    check_deadlines()
    times = [0, 0]
    for b in range(2, 1_000_001):
        x, i = b, 0
        while x >= b:
            x = step(x)
            i += 1
            assert i <= 1005
        times.append(i+times[x])
        assert times[b] <= linear(b)
    print("small starts through", len(times)-1, "longest shortcut time", max(times))
    x = 2602714556700227743
    y = x
    for _ in range(1005):
        assert y >= x
        y = step(y)
    assert y < x
    print("last reported record descends first at 1005")


def logs(x):
    s = 2*sum(x**(2*i+1)/(2*i+1) for i in range(48))
    return s, s+2*x**97/(97*(1-x*x))


def constants():
    a, b = logs(F(1, 3))
    c, d = logs(F(1, 2))
    n = 1054
    assert gcd(n, 665) == 1
    small_lo, small_hi = n*a-665*d, n*b-665*c
    assert small_hi < 0
    assert (c+1005*small_lo)/n > F(1, 1000)
    assert (A+F(1, 3))*1005/(10**6-A*1005) < F(1, 1000)
    eps = F(1, 20000)
    assert -small_lo + F(n, 3*10**9) < eps
    grid = F(2, 3)/(1-eps)/(c/n-(d/n)**2/2)
    assert grid < 4*C*n
    print("grid mean upper bound", float(grid/n))

    assert gcd(Q, P) == 1
    lo, hi = Q*a-P*d, Q*b-P*c
    L = BASE-A*H
    assert L > 10**9 and lo*L > Q*max(A, C)
    assert H*hi + Q*265/L < c
    assert Q*(C*H+265)/L < c
    assert lo*L-A*Q > C*U+265
    assert H < 4*U and U > Q
    print("lower bound on time per multiple", int((lo*L-A*Q-265)/C))
    print("only possible (clock, odd count) differences", [(t*Q, t*P) for t in (1, 2, 3)])


def visitor(x, k, h, extra):
    """Return a smaller unit with inverse slope at most one relative to x."""
    q = x
    for _ in range(h):
        q = step(q)
    # Ratio is (2^d * 3^k)/(3^j * 2^h), where j odd inverses have been used.
    def walk(v, num, den, left):
        if num <= den and v < x:
            return v
        if not left:
            return None
        # The next odd inverse may follow any number of doublings.
        # If even using all remaining odd inverses cannot win, stop.
        cap = den * 3**left
        while num * 2**left <= cap:
            if v % 9 in (2, 8):
                y = walk((2*v-1)//3, 2*num, 3*den, left-1)
                if y is not None:
                    return y
            v *= 2
            num *= 2
        return None

    return walk(q, 3**k, 2**h, k+extra)


def sieve(h=12, extra=5):
    period = 2**h * 3**(extra+1)
    survivors = Counter()
    direct = tried = 0
    assert period % 36 == 0
    for r in range(3, 2**h, 4):
        k, q = 0, r
        hit = False
        for _ in range(h):
            k += q % 2
            q = step(q)
            if q < r:
                hit = True
        for v in range(r, period, 2**h):
            if v % 36 not in (7, 19, 23, 31):
                continue
            tried += 1
            if hit:
                direct += 1
                continue
            x = BASE+(v-BASE) % period
            if visitor(x, k, h, extra) is None:
                survivors[v % 36] += 1
    assert tried == period//9
    print("modulus", period, "entering", tried, "direct", direct)
    print("surviving by mod 36", sorted(survivors.items()), "total", sum(survivors.values()))
    if (h, extra) == (12, 5):
        assert direct == 258552
        assert survivors == {7: 12960, 19: 12000, 23: 12012, 31: 4320}


def audit():
    # Independent exhaustive inverse trees for small parameters.
    for x in range(2, 513):
        if x % 3 == 0:
            continue
        q = x
        k = 0
        for h in range(1, 7):
            k += q % 2
            q = step(q)
            level = [(q, 0)]
            found = False
            for d in range(h+4):
                found |= any(v < x and v % 3 and j <= k+2 and 2**d*3**k <= 2**h*3**j
                             for v, j in level)
                level = ([(2*v, j) for v, j in level]
                         + [((2*v-1)//3, j+1) for v, j in level if v % 3 == 2])
            assert found == (visitor(x, k, h, 2) is not None)
    for h in range(2, 13):
        for a in range(1, 7):
            x = 2**h * (2*pow(2**h, -1, 3**a) % 3**a) - 1
            assert x % 3**a == 1 and (x+1) % 2**h == 0
            assert visitor(x, h, h, a) is None
    print("small inverse trees and 66 protected progressions checked")


if __name__ == "__main__":
    small()
    constants()
    audit()
    sieve()
