"""Finite Euler sums and independent checks of all multiplier counts for k=4.

Usage: python3 verify_powerful_progressions.py pairs.txt 12
The file lists all (first term, step) through height 10**12. Requires mpmath.
"""
import math
import sys
from bisect import bisect_right
from collections import defaultdict
from functools import lru_cache

from mpmath import mp


def factors(n):
    p = 2
    while p*p <= n:
        if n % p == 0:
            power = 0
            while n % p == 0:
                n //= p
                power += 1
            yield p, power
        p += 1 if p == 2 else 2
    if n > 1:
        yield n, 1


def shape(u, v):
    primes = {p for j in range(4) for p, e in factors(u+j*v) if e == 1}
    D = math.prod(primes)
    return (u+3*v)*D**2, D


def squarefree_cubes(bound):
    y = 1
    while y**3 <= bound:
        if all(e == 1 for p, e in factors(y)):
            yield y**3
        y += 1


def multiplicity(U, D, cubes):
    # Every allowed multiplier has a unique form d*x^2*y^3 with d|D,
    # y squarefree and (D,y)=1. Enumerate the square roots by a floor.
    if U == 0:
        return 0
    ds = [1]
    for p, _ in factors(D):
        ds += [p*d for d in ds if p*d <= U]
    ans = 0
    for cube in cubes:
        if cube > U:
            break
        if math.gcd(cube, D) == 1:
            ans += sum(math.isqrt(U//(cube*d)) for d in ds)
    return ans


def read_pairs(path, bound):
    groups = defaultdict(list)
    last = (0, 0)
    with open(path, encoding="ascii") as pairs:
        for line in pairs:
            a, d = map(int, line.split())
            if not (a > 0 and d > 0 and (a,d) > last and a+3*d <= bound):
                raise ValueError(line)
            g = math.gcd(a,d)
            groups[a//g,d//g].append(a+3*d)
            last = a,d
    return groups


def compare(path, power):
    if not 5 <= power <= 12:
        raise ValueError(power)
    mp.dps = 50
    half, third = mp.mpf(1)/2, mp.mpf(1)/3
    K, J = mp.zeta(3*half)/mp.zeta(3), mp.zeta(2*third)/mp.zeta(2)
    heights = [10**k for k in range(5, power+1)]
    groups = read_pairs(path, heights[-1])
    rows = sorted((*shape(u,v), vals) for (u,v), vals in groups.items())
    cubes = list(squarefree_cubes(heights[-1]//rows[0][0]))
    @lru_cache(None)
    def ratio(D,s):
        return mp.fprod((1+p**(-s))/(1+p**(-3*s)) for p,e in factors(D))
    totals = [0]*len(heights)
    fixed = [0]*len(heights)
    partials = []
    C, B, k = mp.mpf(0), mp.mpf(0), 0
    for X in heights:
        while k < len(rows) and rows[k][0] <= X:
            L, D, vals = rows[k]
            if L != vals[0] or any(h % L for h in vals):
                raise ValueError((L, D, vals[:3]))
            for i,H in enumerate(heights):
                actual = bisect_right(vals,H)
                if multiplicity(H//L,D,cubes) != actual:
                    raise ValueError((H,L,D,actual))
                totals[i] += actual
                if L <= heights[0]:
                    fixed[i] += actual
            C += K*ratio(D,half)*L**(-half)
            B -= J*ratio(D,third)*L**(-third)
            k += 1
        partials.append((X,k,C,B))
    if k != len(rows):
        raise ValueError("unaccounted shapes")
    print("X F4 A4 C(X) B(X) one_term(T) two_terms(T) fixed_A fixed_residual B_difference")
    for i, (X,n,c,b) in enumerate(partials):
        u, v = mp.sqrt(X), X**third
        fixed_residual = (partials[0][2]*u-fixed[i])/v
        values = (c,b,C*u,C*u-B*v,fixed[i],fixed_residual)
        # Cancel the square-root term between consecutive powers of ten.
        delta = "-"
        if i:
            delta = mp.nstr((totals[i]-mp.sqrt(10)*totals[i-1]) /
                            ((mp.sqrt(10)-10**third)*heights[i-1]**third),13)
        print(X,n,totals[i],*(mp.nstr(x,13) for x in values),delta)


if __name__ == "__main__":
    compare(sys.argv[1],int(sys.argv[2]))
