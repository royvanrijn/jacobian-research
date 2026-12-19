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


def check_fans():
    """Check the regular cones and negative squares, independently of existence."""
    def chain(index, rays, squares):
        require(len(rays) == len(squares) + 2, "fan length")
        for (i, j), (k, l) in zip(rays, rays[1:]):
            require(i*l - j*k == index, "lattice determinant")
        for a, v, b, weight in zip(rays, rays[1:], rays[2:], squares):
            require(all(i + k == weight*j for i, j, k in zip(a, v, b)), "neighbor sum")

    b = (0, 1)
    for w, W, n1, n2, d2 in [((10, 6), (7, 44), 2, 1, 7), ((13, 11), (6, 88), 1, 2, 3)]:
        chain(2*n1, [(-1, -1), w], [])
        chain(n2*d2, [W, b], [])
        chain(n1, [(n1, 0), b], [])
    # Eighteen sheets, with the smaller determinant first in either labeling.
    w, W = (3, 1), (13, 56)
    chain(2, [(-1, -1), w], [])
    chain(3, [w, (3, 2), (3, 3), b], [2, 1])
    chain(14, [(1, 0), (4, 14), (7, 28), (10, 42), W], [2]*3)
    chain(1, [W, (3, 13), (2, 9), (1, 5), b], [5, 2, 2])
    chain(13, [W, b], [])
    chain(2, [(1, 0), (0, 2)], [])
    # F has two full lifts on the index-seven first arm and index-three second arm.
    w, W = (7, 4), (3, 28)
    chain(3, [(-1, -1), w], [])
    chain(1, [w, (5, 3), (3, 2), (1, 1), b], [2, 2, 3])
    chain(7, [w, (7, 5), (7, 6), (7, 7), b], [2, 2, 1])
    chain(7, [(1, 0), (1, 7), W], [4])
    chain(3, [W, b], [])
    chain(1, [W, (2, 19), (1, 10), b], [2, 2])
    chain(3, [(1, 0), (0, 3)], [])
    w, W = (10, 6), (7, 44)
    chain(2, [w, (8, 5), (6, 4), (4, 3), (2, 2), b], [2]*4)
    chain(10, [w, (10, 7), (10, 8), (10, 9), (10, 10), b], [2, 2, 2, 1])
    chain(8, [(2, 0), (1, 4), (4, 24), W], [6, 2])
    chain(1, [W, (3, 19), (2, 13), (1, 7), b], [3, 2, 2])
    chain(2, [(1, 0), (0, 2)], [])
    w, W = (13, 11), (6, 88)
    chain(1, [w, (7, 6), (1, 1), b], [2, 7])
    chain(13, [w, (13, 12), (13, 13), b], [2, 1])
    chain(8, [(1, 0)] + [(j, 16*j - 8) for j in range(1, 6)] + [W], [3, 2, 2, 2, 2])
    chain(2, [W, (4, 59), (2, 30), b], [2, 2])
    chain(4, [(2, 0), (1, 2), (0, 4)], [2])


def check_overlap(rows, good, retained, removed, remaining, hits):
    def degrees(v):
        factor = v.m * v.d2 * (v.n + 2*v.dH)
        return factor*v.dD, factor*v.dR

    def tail(data):
        return {v for v in data if v.n > v.dH and gcd(v.dH, v.n) == 1}

    require([len(tail(data)) for data in (rows, good, retained, remaining, remaining - hits)]
            == [581, 405, 367, 358, 356], "affine tail counts")
    c = Data(12, 2, 1, 1, 2, 6, 1, 8, 2, 5, 7, 44, 1, 3, 1, 4, 2, 1, 1, 2,
             2, 5, 7, 11, 1, 26)
    d = Data(14, 4, 1, 3, 1, 14, 2, 4, 2, 13, 3, 44, 1, 7, 1, 8, 6, 1, 1, 2,
             1, 13, 3, 11, 2, 34)
    require({v for v in rows if 12 <= v.N <= 14} == {c, d}, "pencil profiles")
    require(not any(v.N in (17, 19) for v in rows), "seventeen or nineteen")
    e = Data(15, 2, 1, 1, 1, 15, 1, 5, 5, 7, 4, 45, 1, 3, 2, 5, 10, 1, 1, 2,
             1, 7, 4, 9, 1, 95)
    f = Data(15, 3, 1, 2, 1, 15, 1, 7, 3, 7, 3, 28, 1, 5, 2, 7, 8, 1, 2, 3,
             1, 7, 3, 4, 1, 35)
    basic = tail(good) - removed - {c, d}
    pencil = tail(remaining) - {c, d}
    final = pencil - hits
    require(len(basic) == 394 and len(pencil) == 357 and len(final) == 355, "overlap")
    require({v for v in basic if v.N <= 15} == {e, f}, "first two profiles")
    require(degrees(e) == (112, 80) and degrees(f) == (147, 63), "component degrees")
    sixteen, = [v for v in basic if v.N == 16]
    require(sixteen in hits and degrees(sixteen) == (99, 66), "sixteen")
    require({v for v in final if max(degrees(v)) < 125} == {e}, "degree overlap")
    require({v for v in basic if v.N <= 17 and max(degrees(v)) >= 125} == {f}, "frontier")
    require([len(data - {f}) for data in (basic, pencil, final)] == [393, 356, 354],
            "square obstruction overlap")
    last = {v for v in final if v != f and max(degrees(v)) >= 125}
    require(len(last) == 353 and min(v.N for v in last) == 18, "last cutoff")
    pair = {Data(18, 2, 1, 1, 1, 18, 1, 14, dr, dd, 13, 56, dd, kr, kd, 14, 4,
                 1, 1, 2, 1, 1, 13, 4, 1, 22) for dr, dd, kr, kd in [(2, 3, 9, 5), (3, 2, 6, 8)]}
    require({v for v in basic if v.N == 18} == pair and pair <= last, "eighteen labels")
    require({degrees(v) for v in pair} == {(156, 104), (104, 156)}, "eighteen degrees")
    stages = [data - {f} - pair for data in (basic, pencil, final, last)]
    require(list(map(len, stages)) == [391, 354, 352, 351], "ruled surface overlap")
    twenty = Data(20, 4, 1, 1, 2, 10, 2, 8, 2, 3, 7, 32, 1, 5, 3, 8, 2, 1, 1, 2,
                  2, 3, 7, 8, 2, 10)
    require({v for v in stages[0] if v.N == 20} == {twenty}, "twenty")
    require({v for v in stages[3] if v.N <= 20} == {twenty}, "twenty with degree test")

    def partial(v):
        factor = v.m * v.dH * v.d2
        return factor*v.dD, factor*v.dR

    def small(v):
        x = max(partial(v))
        return x <= 23 or (x == 24 and max(degrees(v))-x < 84)

    failures = {v for v in stages[0] if small(v)}
    require(failures <= stages[3] and twenty in failures and len(failures) == 3,
            "partial overlap")
    require({(v.N, v.n, v.m, v.dH, v.dD, v.dR, v.d2, v.dQ) for v in failures-{twenty}}
            == {(36, 5, 1, 1, 2, 3, 7, 29), (36, 5, 1, 1, 3, 2, 7, 29)}, "thirty-six")
    require(all(sorted(partial(v)) == [14, 21] for v in failures), "small partial degrees")
    require([len(data-failures) for data in stages] == [388, 351, 349, 348], "partial counts")
    possible = {v for v in stages[0]-failures if max(degrees(v)) >= 125}
    require(min(v.N for v in possible) == 21, "next floor")
    at21 = [v for v in possible if v.N == 21]
    require(len(at21) == 3 and all(v.m == v.n1 == v.iD == v.i2 == v.t1 == 1 for v in at21),
            "twenty-one shared inputs")
    require({(v.n, v.dH, v.n2, v.m2, v.dR, v.dD, v.d2, v.dQ, v.p2,
              partial(v), degrees(v), v in stages[3]) for v in at21} == {
        (2, 1, 1, 5, 7, 10, 4, 65, 215, (40, 28), (160, 112), True),
        (2, 1, 1, 8, 7, 4, 7, 72, 124, (28, 49), (112, 196), True),
        (4, 3, 2, 4, 3, 20, 3, 68, 112, (180, 27), (600, 90), False)}, "twenty-one rows")
    require({v for v in stages[1] if v in at21} == {v for v in at21 if v.n == 2}, "minimum")
    old, = [v for v in stages[0] if v.N == 21 and v not in at21]
    require(degrees(old) == (72, 108) and max(partial(old)) == 24 and not small(old),
            "strict cap at 84")
    # Compare complete labels before subtracting G and H from any list.
    gh = {
        Data(21, 2, 1, 1, 1, 21, 1, 5, 7, 10, 4, 65, 1, 3, 2, 5, 16, 1, 1, 2,
             1, 10, 4, 13, 1, 215),
        Data(21, 2, 1, 1, 1, 21, 1, 8, 7, 4, 7, 72, 1, 3, 5, 8, 13, 1, 1, 2,
             1, 4, 7, 9, 1, 124),
    }
    j = Data(21, 4, 1, 3, 1, 21, 2, 4, 3, 20, 3, 68, 1, 7, 1, 8, 13, 1, 1, 2,
             1, 20, 3, 17, 2, 112)
    first = Data(22, 6, 1, 5, 1, 22, 3, 6, 2, 3, 5, 24, 1, 11, 7, 18, 4, 1, 1, 2,
                 1, 3, 5, 4, 3, 6)
    require({v for v in tail(good) if 21 <= v.N <= 23} == gh | {old, j, first},
            "complete rows at 21 through 23 before minimum and degree filters")
    require(all(gh <= data - failures for data in stages), "both labels in all eight lists")
    after = [data - gh for data in stages]
    require(list(map(len, after)) == [389, 352, 350, 349], "G and H overlap")
    require([len(data - failures) for data in after] == [386, 349, 347, 346],
            "G and H with partial degrees")
    low = {v for v in after[0] if max(degrees(v)) < 125}
    require(low == {e, sixteen, old} and not low & failures, "total degree losses")
    require(after[1] - low == after[3] and low <= after[1], "local tests redundant here")
    require([len(data - low - failures) for data in after[:2]] == [383, 346],
            "degree and partial tests without local tests")
    require({v for v in possible - gh if v.N <= 23} == {j, first}
            and first in after[3] - failures and j not in after[1], "next frontiers")
    require(degrees(first) == (240, 160) and partial(first) == (75, 50), "22 degrees")
    require(min(v.N for v in after[3] - failures - {first}) == 24, "no 23")
    # Actual-profile obstructions. Each predicate uses the full row from the
    # enumeration. The implications for maps are proved in the written note.
    def simple_pole(v):
        return (v.t1 == v.kD == 1 and v.L >= 2 and v.t2 >= 2
                and v.dD > v.dR and v.tD > v.n + v.dH)

    def differential(v):
        if v.m != 1 or {v.dR, v.dD} != {2, 3} or v.d2 <= 1 or v.p2 >= 2*v.d2:
            return False
        return v.N - 1 - v.n + int(v.dH > 1) > (v.n - 1)*(v.d2 - 1)

    base = tail(good)
    poles = {v for v in base if simple_pole(v)}
    diff = {v for v in base if differential(v)}
    losses = poles | diff | {first}
    require(len(base) == 405 and len(poles) == 30 and {d, j} <= poles, "simple poles")
    require(sorted(v.N for v in diff) == [
        16, 18, 18, 21, 24, 24, 36, 36, 45, 72, 72, 72, 72, 80, 99, 120, 120
    ], "strict differential failures")
    require(all(differential(v) for v in hits), "DD covers all three local patterns")
    require({(v.n, v.d2, v.p2) for v in diff if v.N == 24} == {(3, 9, 16)},
            "24 pattern")
    require(len(losses) == 48 and first in base and not differential(first),
            "disjoint losses and separate equality case")
    require(not simple_pole(j._replace(kD=2)) and
            not any(differential(v._replace(m=2)) for v in pair), "predicate controls")
    require(poles - after[0] == {d} and not poles & after[1], "minimum overlap")
    require(diff - after[0] == pair and diff & hits == {sixteen, old},
            "ruled and local overlaps")
    require(diff & failures == failures - {twenty} and losses & low == {sixteen, old},
            "degree overlaps")
    updated = [data - losses for data in after]
    require(list(map(len, updated)) == [344, 336, 336, 335], "new counts")
    require(updated[1] == updated[2], "no further local losses")
    require([len(data - failures) for data in updated] == [343, 335, 335, 334],
            "new counts with partial degrees")
    for data, size in zip(updated[:2], [342, 334]):
        require(data & low == {e} and data & failures == {twenty}, "only E and twenty")
        require(len(data - low - failures) == size, "both degree tests")
    require(updated[1] - low == updated[3], "same final set without local tests")
    require(sorted(v.N for v in updated[0] if v.N <= 24) == [15, 20, 24], "low sheets")
    last24 = Data(24, 2, 1, 1, 2, 12, 1, 8, 4, 11, 7, 100, 1, 3, 1, 4, 8, 1, 1, 2,
                  2, 11, 7, 25, 1, 208)
    require({v for v in base - diff if v.N == 24} == {last24}, "24 after DD alone")
    require(degrees(last24) == (308, 112) and partial(last24) == (77, 28), "24 degrees")
    for data in updated[:2]:
        surviving = data - low - failures
        require({v for v in surviving if v.N <= 24} == {last24} and
                min(v.N for v in surviving - {last24}) == 25, "next frontier")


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
    check_fans()
    check_overlap(rows, good, retained, removed, remaining, hits)
    print("PASS 857 rows through 120 and fans C, D, F and both markings at eighteen. "
          "Excluding G and H leaves 389, 352, 350, 349. "
          "With partial degrees: 386, 349, 347, 346. "
          "Both degree tests without III: 383, or 346 with the minimum. "
          "After SP, DD and EQ: 344, 336, 336, 335 before partial degrees. "
          "Both degree tests without III: 342, or 334 with the minimum. "
          "First remaining label at 24.")


if __name__ == "__main__":
    check()
