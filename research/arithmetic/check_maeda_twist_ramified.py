"""Finite rank tests for M84. CPython 3.12.3, standard library."""

from functools import cache
from itertools import product
from math import comb, isqrt

from check_maeda_twist_three import (
    I, Q, R, S, TRIANGLE, U, adj, det, edges, hecke, mul, power_sums, rank, red,
    require, residue, sigma, special, transform,
)


def weighted_degree():
    group = sorted({red(g) for g in product(range(3), repeat=4) if det(g) % 3})
    reps, index = [], {}
    for g in group:
        if g not in index:
            for h, sign in ((I, 1), (S, -1), (R, 1), (mul(S, R), -1)):
                index[red(mul(g, h))] = len(reps), sign, h
            reps.append(g)
    require(len(group) == len(index) == 24 and len(reps) == 6)

    def weight(i, j, k):
        return 2*i+3*j+k

    mon = [(i, j, k) for i in range(5) for j in range(3) for k in range(9)
           if weight(i, j, k) <= 8]
    require(len(mon) == 41)
    logs = {pow(4, i, 27): i for i in range(9)}

    @cache
    def basis(x, y, z):
        return [comb(x, i)*comb(y, j)*comb(z, k) % 3 for i, j, k in mon]

    def value(g):
        a, b, c, _ = g
        require(b % 3 == c % 3 == 0)
        inv = pow(a, -1, 27)
        return basis(logs[a*a*pow(det(g), -1, 27) % 27],
                     (c*inv % 27)//3, (b*inv % 27)//3)

    def relations(g, terms):
        trans = []
        for h, w in terms:
            j, sign, t = index[red(mul(g, h))]
            v = mul(mul(mul(g, h), adj(t)), adj(reps[j]))
            trans.append((41*j, sign*w, v))
        for x, y, z in mon:
            k = (4**x, 3*z*4**x, 3*y*4**x, 1+9*y*z*4**x)
            row = [0]*246
            for offset, w, v in trans:
                for i, b in enumerate(value(mul(k, v))):
                    row[offset+i] += w*b
            yield row

    rows = [r for g in group for r in relations(g, TRIANGLE)]
    rows.extend(r for p in (2, 7) for g in reps for r in relations(g, hecke(p)))
    require(rank(rows, 246) == 216)
    top = []
    for s in range(6):
        for j, t in enumerate(mon):
            if weight(*t) == 8:
                row = [0]*246
                row[41*s+j] = 1
                top.append(row)
    require(rank(rows+top, 246) == 219)
    for u in (1, 2):
        test = rows[:]
        for s in range(6):
            for i, j, k in mon:
                if weight(i, j, k) == 5:
                    row = [0]*246
                    row[41*s+mon.index((i, j+1, k))] = 1
                    row[41*s+mon.index((i, j, k+3))] = -u
                    test.append(row)
        require(rank(test, 246) == rank(test+top, 246) == 219, u)


def forms(u):
    qs = [(a, b, c) for a, b, c in product(range(27), repeat=3)
          if (a*c-b*b-3*u) % 27 == 0 and
          (a % 3 == 1 or (a % 3 == 0 and c % 3 == 1))]
    index = {q: i for i, q in enumerate(qs)}
    require(len(qs) == 324)

    def add(row, r, w=1):
        r = tuple(x % 27 for x in r)
        sign = 1 if r in index else -1
        row[index[tuple((sign*x) % 27 for x in r)]] += sign*w

    rows = []
    tests = ([(I, 1), (S, 1)], TRIANGLE, [(I, 1), (R, -1)], hecke(2), hecke(7))
    for terms, expected in zip(tests, (162, 269, 303+u, 319+u, 320+u)):
        for q in qs:
            row = [0]*324
            for g, w in terms:
                add(row, transform(q, g), w)
            rows.append(row)
        require(rank(rows, 324) == expected, u, expected)

    # To divide a transformed coefficient by 3, lift that coefficient mod 81.
    for q in qs:
        a, b, c = q
        if a % 3:
            t = b*a % 3
            c = (3*u+b*b)*pow(a, -1, 81) % 81
            r = (3*a, b-a*t, (c-2*b*t+a*t*t)//3)
        else:
            t = 0
            a = (3*u+b*b)*pow(c, -1, 81) % 81
            r = (a//3, b, 3*c)
        require(tuple(x % 27 for x in (a, b, c)) == q)
        require((r[0]*r[2]-r[1]**2-3*u) % 27 == 0)
        row = [0]*324
        add(row, q, -1)
        for e in edges(t, 3):
            add(row, transform(r, e))
        rows.append(row)
    require(rank(rows, 324) == 321+u)
    if u == 1:
        row = [0]*324
        q = (2, -1, 2)
        require(transform(q, U) == (2, 26, 2))
        add(row, q)
        rows.append(row)
    require(rank(rows, 324) == 323)

    D, s, t, v = (24, 16, 10, 2) if u == 1 else (12, 22, 4, 1)
    require((D*s*s+12*u) % 81 == 0 and s % 3 == 1)
    require(t*t-D*v*v == 4 and all(isqrt(4+D*j*j)**2 != 4+D*j*j for j in range(1, v)))
    row = [0]*324
    for e in edges(t//2, v):
        add(row, transform((s, 0, -s*D//4), e))
    rows.append(row)
    require(rank(rows, 324) == 324)


def arithmetic():
    for D in (12, 21, 24, 33, 57, 69, 93, 105, 129, 141):
        d = D//3
        pairs = [(v, (D-v*v)//4) for v in range(-isqrt(D), isqrt(D)+1)
                 if (D-v*v) % 4 == 0]
        c = sum(15*(9*v*v-D)*sigma(r, 3) for v, r in pairs)
        L = special(D, 2)
        require(sum(sigma(r, 1) for _, r in pairs) == -5*L)
        if d % 3 == 1:
            require(c % 9 == 0 and c//9 % 3 == residue(d*L, 3), D)
            if d > 4:
                require(c//9 % 3 == residue(Q(power_sums(-d)[1], d), 3), D)
            else:
                require(c == 1440)
        else:
            require(c % 81 == 0 and c//81 % 3 == residue(d*L/3, 3), D)
            if d == 8:
                require(c == -12960 and L == -6)


if __name__ == "__main__":
    weighted_degree()
    for u in (1, 2):
        forms(u)
    arithmetic()
    print("M84 passed. Weighted rank 219 before and after the top rows.")
    print("Both ramified ranks 323, rising to 324 with the reference cycle.")
