"""Exact two-pair search at orders 2,3,4. Run from the repository root."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from math import prod

from flint import fmpz, fmpz_poly

from verify_sfc_ternary_near_zeros import (
    BASE, X, coefficients, integral, pair, require, sylvester,
)

LIMIT = 10
BASE_Z = integral(BASE)


def bezout(c, d):
    """Three rows from the Bezoutian, followed by C (ascending powers)."""
    a = [[0]*4 for _ in range(3)]
    for i in range(4):
        for j in range(i+1, 5):
            f = c[i]*d[j]-(d[i]*c[j] if j < 4 else 0)
            for k in range(i, min(j, 3)):
                a[k][i+j-1-k] += f

    def minors(u, v):
        return [u[i]*v[j]-u[j]*v[i] for i in range(4) for j in range(i+1, 4)]

    return sum(s*x*y for s, x, y in zip([1, -1, 1, 1, -1, 1],
                                        minors(a[0], a[1]), minors(a[2], c)[::-1]))


def clear(g, m, r, x):
    n = m*(x+g)
    return prod(n+i+1 for i in range(g*r))*prod(n-i for i in range(g*r, m*g))


def joint(g, k):
    """Pack X^i Y^j at i+(44g+1)j, then unpack to rows in X."""
    width = 44*g+1
    entries = {}
    for m in (2, 3, 4):
        for r in range(m+1):
            a = clear(g, m, r, X).coeffs()
            b = clear(k, m, r, X).coeffs()
            entries[m, r] = fmpz_poly([v*u for v in b for u in a+[0]*(width-len(a))])
    w = {(i, j, l): entries[i+j+l, abs(i-j)]*v for (i, j, l), v in BASE_Z.items()}
    p = bezout(*coefficients(w)[2:]).coeffs()
    require(len(p) <= width*(44*k+1))
    return [fmpz_poly(p[i:i+width]) for i in range(0, width*(44*k+1), width)]


@lru_cache(maxsize=16384)
def numeric(g, x):
    return {(m, r): clear(g, m, r, fmpz(x))
            for m in (2, 3, 4) for r in range(m+1)}


def at(g, k, x, y):
    p, q = numeric(g, x), numeric(k, y)
    w = {(i, j, l): p[i+j+l, abs(i-j)]*q[i+j+l, abs(i-j)]*v
         for (i, j, l), v in BASE_Z.items()}
    return bezout(*coefficients(w)[2:])


def transpose(rows, g):
    return [fmpz_poly([p[i] for p in rows]) for i in range(44*g+1)]


def radial(rows, g, k):
    require(len(rows) == 44*k+1)
    for j, p in enumerate(reversed(rows)):
        require(p.degree() <= 44*g)
        for i in range(44*g+1):
            n, a = i+j, p[44*g-i]
            if n < 10:
                require(a == 0)
            elif n < 15:
                require(a < 0)
            elif n > 15:
                require(a > 0)


def edge(g):
    return 18*g*g-g


def scan(rows, g, k):
    # Specialize the first height. All except the top 16 rows are positive.
    high = rows[-16:]
    count, largest = 0, 0
    for x in range(edge(g)+1):
        a = [p(x) for p in high]
        require(a[-1] != 0)
        if a[-1] > 0:
            require(x < edge(g))
            require(all(v >= 0 for v in a))
            continue
        negative = False
        for v in a:
            if v < 0:
                negative = True
            if negative:
                require(v <= 0)

        def sign(y):
            z = at(g, k, x, y)
            if z == 0:
                raise ArithmeticError(f"zero at {(g, x+g, k, y+k)}")
            return z > 0

        if x == edge(g):
            require(not sign(edge(k)))
        # The leading approximation 1/(tau - g^2/h) only seeds the bracket.
        den = max(1, 11686*(x+g)-100000*g*g)
        lo, hi = 0, max(1, (100000*k*k*(x+g))//den-k)
        if sign(hi):
            lo = hi
            hi += 1
            while sign(hi):
                lo, hi = hi, hi+2*(hi-lo)
        else:
            step = 1
            lo = max(0, hi-step)
            while lo and not sign(lo):
                hi, step = lo, 2*step
                lo = max(0, hi-step)
        while hi-lo > 1:
            mid = (lo+hi)//2
            if sign(mid):
                lo = mid
            else:
                hi = mid
        require(hi == lo+1 and sign(lo) and not sign(hi))
        count += 1
        largest = max(largest, hi+k)
    return count, largest


def check(gaps):
    g, k = gaps
    rows = joint(g, k)
    radial(rows, g, k)
    for x, y in [(0, 0), (1, 3), (edge(g), edge(k))]:
        require(fmpz_poly([p(x) for p in rows])(y) == at(g, k, x, y))
    first = scan(rows, g, k)
    second = scan(transpose(rows, g), k, g) if g != k else (0, 0)
    return first[0]+second[0], max(first[1], second[1])


def controls():
    for c, d in [([-1, 0, 0, 1], [-1, 0, 0, 0, 1]),
                 ([3, 5, 1, 2], [1, 8, 9, 6, 1]),
                 ([2, 3, 1, 0], [1, 0, 0, 1, 0])]:
        z = bezout(c, d)
        require((z == 0) == (c[0] != 3))
    for g, k, h, H in [(1, 1, 9, 1495523), (2, 3, 67, 159), (4, 1, 4, 2)]:
        w = {key: a*pair(h, g, *key)*pair(H, k, *key) for key, a in BASE.items()}
        c, d = coefficients({key: v*X**0 for key, v in integral(w).items()})[2:]
        val = sylvester(c, d)
        require(val == bezout(c, d))
        require(val[0]*at(g, k, h-g, H-k) > 0)


if __name__ == "__main__":
    controls()
    gaps = [(g, k) for g in range(1, LIMIT+1) for k in range(g, LIMIT+1)]
    gaps.sort(key=lambda t: -t[0]*t[1])
    with ProcessPoolExecutor(max_workers=5) as pool:
        out = list(pool.map(check, gaps))
    print("gap pairs", len(out), "slices", sum(edge(g)+1 for g in range(1, LIMIT+1))*LIMIT)
    print("strict brackets", sum(n for n, _ in out), "largest upper height", max(h for _, h in out))
    print("all integer heights excluded")
