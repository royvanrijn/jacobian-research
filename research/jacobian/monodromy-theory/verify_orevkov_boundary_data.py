"""Adachi I, Section 6, II, Definition 3.1, III, Corollary 3.3, and IV, Table 4.

This enumerates numerical tuples only. It cannot certify geometric realization.
Run with standard Python 3.12. All comparisons use integers.
"""

from collections import Counter
from functools import cache
from math import gcd
from typing import NamedTuple


class Data(NamedTuple):
    N: int
    n: int
    m: int
    dH: int
    n1: int
    m1: int
    n2: int
    m2: int
    dR: int
    dD: int
    d2: int
    dQ: int
    iD: int
    kR: int
    kD: int
    iQ: int
    kQ: int
    i2: int
    k2: int
    iL: int
    t1: int
    tD: int
    t2: int
    tQ: int
    L: int
    p2: int


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


@cache
def divisors(n):
    return tuple(i for i in range(1, n + 1) if n % i == 0)


def enumerate_data(cap):
    for kR in range(3, cap // 2 + 1):
        for dR in range(2, cap // kR + 1):
            m1 = kR * dR
            for n1 in range(1, cap // m1 + 1):
                N = m1 * n1
                for m in divisors(gcd(n1, kR)):
                    for i2 in divisors(gcd(n1, kR) // m):
                        t1 = n1 // (m * i2)
                        for iD in divisors(kR // (m * i2)):
                            x = kR // (m * i2 * iD)
                            if x < 3:
                                continue
                            for dD in divisors(m1 - iD):
                                if dD < 2 or gcd(dR, dD) != 1 or dD % iD:
                                    continue
                                tD = dD // iD
                                kD = (m1 - iD) // dD
                                iQ = kR + kD
                                kQ = m1 - iQ
                                if kQ < 1:
                                    continue
                                for L in divisors(n1 * iQ // m):
                                    n2 = m * L
                                    m2 = n1 * iQ // n2
                                    for k2 in divisors(m2 - i2):
                                        iL = k2 + 1
                                        n = L * iL
                                        dH = x - n
                                        d2 = (m2 - i2) // k2
                                        if dH < 1 or d2 < 2 or d2 % i2:
                                            continue
                                        t2 = d2 // i2
                                        z = L * tD * t2 - t1
                                        if z < 1 or z % x:
                                            continue
                                        tQ = z // x
                                        if tQ * m2 % n1:
                                            continue
                                        dQ = tQ * m2 // n1
                                        p2 = dR * dD * d2 - dQ
                                        if p2 < 1 or gcd(d2, p2) != 1:
                                            continue
                                        yield Data(N, n, m, dH, n1, m1, n2, m2, dR, dD, d2, dQ,
                                                   iD, kR, kD, iQ, kQ, i2, k2, iL,
                                                   t1, tD, t2, tQ, L, p2)


def relations(r):
    (N, n, m, dH, n1, m1, n2, m2, dR, dD, d2, dQ, iD, kR, kD, iQ, kQ,
     i2, k2, iL, t1, tD, t2, tQ, L, p2) = r
    x = n + dH
    return all((
        min(r) > 0, N == n1 * m1, min(dR, dD, d2) >= 2,
        gcd(dR, dD) == gcd(d2, p2) == 1, p2 + dQ == dR * dD * d2,
        t1 + x * tQ == L * tD * t2,
        dD == iD * tD, d2 == i2 * t2, tQ * m2 == n1 * dQ,
        tQ * iQ == n2 * dQ, n2 == m * L, n == iL * L,
        kR * dR == iD + kD * dD == iQ + kQ == m1, i2 + k2 * d2 == m2,
        iQ == kR + kD, iL == k2 + 1,
        tD * t1 * m1 == x * n1 * dR * dD, t2 * tQ * L * m2 == n2 * dQ * d2 * t1,
        m * i2 * t1 == n1, m * iD * i2 * x == kR,
    ))


def obstructions(r):
    a, rem = divmod(r.L - r.dH * r.t2, r.dH + r.n)
    require(not rem, "nonintegral auxiliary determinant")
    b = r.tD * r.t2 * a - r.tQ
    return gcd(r.t2, a) != 1, gcd(r.tD, b) != 1, gcd(r.dH, r.n) != 1


def series(e):
    return Data(9*e, 2, 1, 1, 1, 9*e, 1, 3*e+2, 3, 4*e, 3*e+1,
                (4*e+1)*(3*e+2), e, 3*e, 2, 3*e+2, 6*e-2, 1, 1, 2,
                1, 4, 3*e+1, 4*e+1, 1, 24*e*e+e-2)


def check():
    rows = list(enumerate_data(120))
    require(len(rows) == len(set(rows)) == 857, "count or duplicates")
    require(all(r.N <= 120 and relations(r) for r in rows), "relation")
    require([r for r in rows if r.N <= 9] == [series(1)], "small data")
    require(not relations(series(3)) and not relations(series(1)._replace(dQ=24)),
            "gcd or determinant control")
    require([sum(col) for col in zip(*(obstructions(r) for r in rows))] == [156, 117, 7],
            "individual coprimality failures")
    good = [r for r in rows if not any(obstructions(r))]
    require(len(good) == 587, "combined coprimality failures")
    counts = Counter()
    retained = []
    for r in good:
        if r.t1 in (1, 2) and r.dH + r.n < r.tD:
            counts[r.t1, "pencil"] += 1
            if r.L >= 2:
                counts[r.t1, "positive genus"] += 1
                if r.t1 * min(r.kR, r.kD) < min(r.t2, r.L):
                    counts[r.t1, "excluded"] += 1
                    continue
        retained.append(r)
    for name, pair in [("pencil", (235, 41)), ("positive genus", (81, 9)),
                       ("excluded", (78, 8))]:
        require((counts[1, name], counts[2, name]) == pair, name)
    removed = {series(e) for e in range(1, 120 // 9 + 1) if e % 3}
    require(len(removed) == 9 and removed.issubset(retained), "series overlap")
    remaining = set(retained) - removed
    require(len(remaining) == 492, "filtered count")
    r = Data(10, 2, 1, 3, 1, 10, 1, 8, 2, 3, 7, 32, 1, 5, 3, 8, 2, 1, 1, 2,
             1, 3, 7, 4, 1, 10)
    other = Data(10, 4, 1, 1, 1, 10, 2, 3, 2, 9, 2, 21, 1, 5, 1, 6, 4, 1, 1, 2,
                 1, 9, 2, 7, 2, 15)
    require({v for v in rows if 10 <= v.N <= 11} == {r, other}, "ten and eleven")
    require({v for v in remaining if v.N <= 11} == {r}, "remaining small profile")
    require(obstructions(other)[0], "rejected ten-sheet profile")
    excluded = {(16, 5, 3, 2, 3, 5, 3), (21, 5, 2, 3, 2, 7, 4), (22, 10, 1, 2, 3, 3, 2)}
    hits = {v for v in rows if (v.N, v.n, v.dH, v.dR, v.dD, v.p2, v.d2) in excluded}
    require(sorted(v.N for v in hits) == [16, 21, 22], "local rows")
    require(sorted(v.N for v in hits & remaining) == [16, 21], "local overlap")
    require(all(any(obstructions(v)) for v in hits if v.N == 22), "degree 22 overlap")
    require(len(remaining - hits) == 490, "combined count")
    print("PASS 857 rows through 120, 587 after coprimality, 501 after the pencil test, "
          "492 after deleting the series, 490 after the three local tests. One row through eleven.")


if __name__ == "__main__":
    check()
