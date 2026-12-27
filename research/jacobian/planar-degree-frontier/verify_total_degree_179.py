#!/usr/bin/env python3
"""All initial states from 175 to 179 and the (70,175) chart at (10,25)."""

from fractions import Fraction as F
from functools import lru_cache
from math import comb, gcd

import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_total_degree_134 import options
from verify_total_degree_139 import splits


def census():
    rows = {}
    for degree, expected in [(175, 160), (176, 145), (177, 77), (178, 0), (179, 0)]:
        count = 0
        for n in range(3, degree // 3 + 1):
            if degree % n:
                continue
            for m in range(2, n):
                if gcd(m, n) != 1:
                    continue
                for a in range((29 + n) // n, (degree // n + 1) // 2):
                    count += 1
                    b = degree // n - a
                    if op := options(m, n, a, 1, b, -1):
                        rows[m, n, a, b] = op
        assert count == expected
    for m, part in [(2, (3,)), (3, (2, 1))]:
        op = rows.pop((m, 5, 7, 28))
        assert len(op) == 29
        assert all(s == 0 and 21 in (j, *p) and 7 not in (j, *p) for s, j, p in op)
        assert options(m, 5, 7, 1, 21, 0) == ((F(2, 7), 0, part),)
    assert rows == {
        (4, 7, 5, 20): ((F(1, 5), 0, (2, 1, 1)), (F(1, 5), 0, (2, 2))),
        (5, 7, 5, 20): ((F(1, 5), 0, (3, 1)),),
        (2, 5, 10, 25): ((F(1, 3), 1, (8,)),),
        (3, 4, 16, 28): (
            (F(1, 2), 0, (12, 1, 1)),
            (F(1, 2), 0, (12, 2)),
            (F(1, 2), 2, (12, 1)),
        ),
    }
    assert F(7 * 4 - 1, 7 * 12 - 1) == F(27, 83) and 83 > 4 * 12
    print("382 states. Five rows at 175 and one at 176.")


def nine_sheets():
    assert options(3, 4, 16, 2, 12, F(1, 2)) == ((F(5, 8), 0, (3,)),)
    assert options(3, 4, 19, 8, 3, F(5, 8)) == ((F(25, 32), None, ()),)
    assert splits(7, 4, 1, -1) == {
        (F(3, 2), 0, (2,)),
        (F(3, 2), 2, (1,)),
        (F(5, 3), 1, (1,)),
    }
    assert 8 * 9 + 2 * 6 + 48 == 132
    assert 2 * 32 + 8 == 72 and 4 + 4 + 1 == 9
    print("Pole charts and all opposite split options checked.")


def leading():
    a, b, c, t = sp.symbols("a b c t")
    A = [1, a, b, c]
    B = [1]
    eq = []
    for k in range(1, 11):
        h = sp.expand(
            sum(
                (1 + 7 * i - 2 * k) * A[i] * B[k - i]
                for i in range(max(k - 8, 1), min(k, 3) + 1)
            )
        )
        if k <= 8:
            B.append(h / (2 * k - 1))
        else:
            eq.append(h)

    def basis(value):
        return sp.groebner(
            eq + [t * c - 1, a - value], t, c, b, a, order="grevlex", domain=sp.QQ
        )

    assert basis(0).contains(sp.Integer(1))
    G = basis(1).fglm("lex")
    cubic = 13601984 * b**3 - 13311555 * b**2 + 4381200 * b - 486000
    relation = 735 * c - 3058 * b**2 + 1790 * b - 300
    assert sp.Poly(cubic, b).is_irreducible
    assert G.contains(cubic) and G.contains(relation)
    p = 151
    assert int(cubic.subs(b, -55)) % p == int(relation.subs({b: -55, c: 36})) % p == 0
    assert (13601984 * 735) % p and sp.Poly(cubic, b).content() == 1
    K = sp.GF(p)

    def reduce_coeff(expr):
        v = sp.sympify(expr).subs({a: 1, b: -55, c: 36})
        return K.convert(sp.numer(v)) / K.convert(sp.denom(v))

    P, Q = ([reduce_coeff(v) for v in group] for group in (A, B))
    assert list(map(int, P)) == [1, 1, 96, 36]
    assert list(map(int, Q)) == [1, 6, 58, 88, 111, 104, 79, 8, 122]
    assert all(
        not sum(
            (
                K.convert(7 * i - 2 * k + 1) * P[i] * Q[k - i]
                for i in range(max(k - 8, 0), min(k, 3) + 1)
            ),
            K.zero,
        )
        for k in range(1, 12)
    )
    print("Scalar cubic and reduction modulo 151 checked.")
    return p, P, Q


def layers():
    p, P, Q = leading()
    K = sp.GF(p)
    R, *gs = ring("delta,h,r,s,t", K)
    delta, h = gs[:2]
    weights = [2, 1]

    @lru_cache(None)
    def support(m, k):
        return [
            (m, (5 * j - m + k) // 3, j)
            for j in range(5 * m + 1)
            if (5 * j - m + k) % 3 == 0 and 0 <= 5 * j - m + k <= 30 * m
        ]

    coeff = {
        (m, 5 * j + off, 3 * j + 1): R.ground_new(u)
        for m, v, off in [(2, P, 1), (5, Q, 0)]
        for j, u in enumerate(v)
    }
    vals = coeff.copy()
    conditions = []
    stats = []
    free = []

    def layer(k):
        variables = []
        for m in (2, 5):
            for key in support(m, k):
                _, i, j = key
                # The lower terms of the basis involve only earlier layers.
                shift = sum(
                    (
                        coeff.get((m, i + d, j + d), R.zero)
                        * comb((i + d) // 2, d)
                        * delta**d
                        for d in range(1, min(5 * m - j, i, k // 2) + 1)
                    ),
                    R.zero,
                )
                if i > 2 * j:
                    coeff[key] = R.zero
                elif j == 5 * m:
                    coeff[key] = coeff[m, 8 * m, j] * comb(2 * m, i - 8 * m) * h**k
                elif i == j == 0 or (m == 5 and i == j and i in (1, 2)):
                    coeff[key] = R.zero
                else:
                    variables.append(key)
                vals[key] = shift + coeff.get(key, R.zero)
        n = len(variables)
        M = {}
        rhs = {}
        # Collect Jacobian coefficients by v-exponent, then augment by the identity.
        for l in range(k + 1):
            for x in support(2, l):
                _, i, j = x
                for y in support(5, k - l):
                    _, a, b = y
                    D = K.convert(i * b - j * a)
                    if not D:
                        continue
                    r = j + b - 1
                    row = M.setdefault(r, [K.zero] * n)
                    if x in variables:
                        row[variables.index(x)] += D * vals[y].get(R.zero_monom, K.zero)
                    elif y in variables:
                        row[variables.index(y)] += D * vals[x].get(R.zero_monom, K.zero)
                    rhs[r] = rhs.get(r, R.zero) - vals[x] * vals[y] * D
        inds = sorted(M)
        L = len(inds)
        A = [M[t] + [K.convert(int(t == u)) for u in inds] for t in inds]
        rows, piv = DomainMatrix(A, (L, n + L), K).rref()
        f = []
        for j, key in enumerate(variables):
            if j not in piv:
                coeff[key] = gs[len(weights)]
                weights.append(k)
                free.append(key)
                f.append(key)
        C = []
        for row, pivot in zip(rows.to_list(), piv):
            r = sum(
                (rhs.get(t, R.zero) * v for t, v in zip(inds, row[n:]) if v), R.zero
            )
            r -= sum(
                (
                    coeff[x] * v
                    for j, (x, v) in enumerate(zip(variables, row))
                    if j not in piv and v
                ),
                R.zero,
            )
            if pivot < n:
                coeff[variables[pivot]] = r
            elif r:
                C.append(r)
        for key in variables:
            vals[key] += coeff[key]
        conditions.extend(C)
        stats.append((n, L, len(f), len(C)))

    for k in range(1, 13):
        layer(k)
    assert free == [(5, 39, 24), (5, 38, 23), (5, 40, 24)]
    assert weights == [2, 1, 2, 4, 5]
    assert stats == [
        (10, 11, 0, 0),
        (11, 11, 1, 0),
        (10, 12, 0, 0),
        (11, 11, 1, 0),
        (11, 12, 1, 0),
        (10, 12, 0, 0),
        (10, 11, 0, 1),
        (10, 12, 0, 1),
        (8, 12, 0, 3),
        (8, 11, 0, 3),
        (8, 12, 0, 4),
        (6, 12, 0, 5),
    ]
    assert len(conditions) == 17
    print("12 layers and 17 homogeneous equations checked.")
    verify_span(conditions, weights, p)


def verify_span(conditions, weights, p):
    # A full row span in weight 20 contains a pure power of each variable.
    @lru_cache(None)
    def monomials(k, j=0):
        if j == len(weights):
            return [()] if k == 0 else []
        return [
            (i, *t)
            for i in range(k // weights[j] + 1)
            for t in monomials(k - i * weights[j], j + 1)
        ]

    def terms(c):
        return {a[: len(weights)]: int(u) % p for a, u in c.items()}

    equations = []
    for c in conditions:
        form = terms(c)
        assert len(form) == len(c)
        (degree,) = {sum(i * j for i, j in zip(key, weights)) for key in form}
        equations.append((degree, form))

    def rank(N):
        basis = {t: i for i, t in enumerate(monomials(N))}
        pivots = {}
        count = 0
        for d, form in equations:
            for a in monomials(N - d):
                row = {
                    basis[tuple(i + j for i, j in zip(a, b))]: u
                    for b, u in form.items()
                }
                count += 1
                while row:
                    j = min(row)
                    if j not in pivots:
                        u = pow(row[j], -1, p)
                        pivots[j] = {k: v * u % p for k, v in row.items()}
                        break
                    u = row[j]
                    for k, v in pivots[j].items():
                        w = (row.get(k, 0) - u * v) % p
                        if w:
                            row[k] = w
                        else:
                            row.pop(k, None)

        assert count == 652 and len(pivots) == len(basis) == 273
        assert all(N % w == 0 for w in weights)
        print("Weight 20 spans all 273 monomials modulo 151.")

    rank(20)


if __name__ == "__main__":
    census()
    nine_sheets()
    layers()
