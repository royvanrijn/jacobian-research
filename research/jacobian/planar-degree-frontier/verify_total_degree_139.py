#!/usr/bin/env python3
"""Check the last 135 face, the 136--143 census and the (56,140) system."""

import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from hashlib import sha256
from math import comb, gcd
from pathlib import Path
from zipfile import ZipFile

import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_total_degree_134 import options, partitions


def census():
    states = []
    for n in range(3, 143 // 3 + 1):
        for m in range(2, n):
            if gcd(m, n) != 1:
                continue
            for a in range((29 + n) // n, 143 // (2 * n) + 1):
                for b in range(a + 1, 143 // n - a + 1):
                    if 135 < n * (a + b) <= 143:
                        states.append((m, n, a, b))
    assert len(states) == 388
    assert sum(n * (a + b) < 140 for m, n, a, b in states) == 131
    rows = {
        (m, n, a, b): opts
        for m, n, a, b in states
        if (opts := options(m, n, a, 1, b, F(-1)))
    }
    assert rows == {
        (2, 5, 7, 21): ((F(2, 7), 0, (3,)),),
        (3, 5, 7, 21): ((F(2, 7), 0, (2, 1)),),
    }
    print("Census through 143:", len(states), "additional states.", rows)


def splits(x, d, ell, previous):
    """Genuine splits for an anchor (x,d) on the opposite side."""
    out = set()
    for j in range(d):
        for delta in range(1, ell * (d - j) * 3):
            s = F(delta, ell * (d - j))
            if not previous < s < F(x, d) or s <= 1:
                continue
            gap = (ell * s).denominator
            assert (d - j) % gap == 0
            r = (d - j) // gap
            order = (s - 1) / (x - d * s)
            for part in partitions(r, r):
                if gap * len(part) + bool(j) < 2:
                    continue
                if any(a and (order * a).denominator == 1 for a in (j, *part)):
                    out.add((s, j, part))
    return out


def triple_split():
    """The two determinants and the normalized critical coefficient."""
    S, T, A = sp.symbols("S T A")
    X, Y = 1 / (S * T**2), S**2 * T**5
    assert X**2 * Y == T
    assert sp.cancel(X.diff(S) * Y.diff(T) - X.diff(T) * Y.diff(S)) == -T**2
    f = T**3 * (T - A)
    D = (3 * (T - A) ** 2 / 7 + 3 * A * (T - A) / 4) / T
    assert sp.cancel(D.diff(T) + f.diff(T) * D / (3 * f)) == 1
    assert sp.expand(T * D).subs(T, 0) == -9 * A**2 / 28
    M = 6
    e = 3 * M
    assert 2 * (e + 1) - 3 * M - 1 == e + 1
    assert F(-(e + 1) * M, e) == F(-19, 3)
    print("Triple split: forced order -19/3 at the second face.")


def opposite():
    assert splits(11, 4, 1, -1) == {
        (2, 3, (1,)),
        (2, 1, (3,)),
        (2, 0, (3, 1)),
        (F(5, 2), 2, (1,)),
        (F(5, 2), 0, (2,)),
        (F(8, 3), 1, (1,)),
    }
    assert splits(9, 3, 1, 2) == {(F(5, 2), 1, (1,))}
    assert not splits(6, 2, 1, F(5, 2)) and not splits(6, 2, 2, F(5, 2))
    print("Opposite splits and successor splits checked.")


def quartic():
    z, A, B, C, D, U, V, W, Z = sp.symbols("z A B C D U V W Z")
    H = 1 + A * z + B * z**2 + C * z**3 + D * z**4
    G = 1 + U * z + V * z**2 + W * z**3
    L = sp.expand(6 * z * H * G.diff(z) + (2 * z * H.diff(z) - 26 * H) * G)
    for var, i in [(U, 1), (V, 2), (W, 3)]:
        term = L.coeff(z, i)
        assert term.coeff(var) == 6 * i - 26
        L = sp.expand(L.subs(var, sp.solve(term, var)[0]))
    assert L.coeff(z, 7) == 0

    def basis(*extra):
        return sp.groebner(
            [L.coeff(z, i) for i in range(4, 7)] + [Z * D - 1, *extra],
            Z,
            D,
            C,
            A,
            B,
            domain=sp.QQ,
        )

    assert basis(A, B - 1).contains(sp.Integer(1)) and basis(A, B).contains(
        sp.Integer(1)
    )
    gb = basis(A - 1)
    M = gb.polys[-1].as_expr()
    C0 = gb.reduce(C)[1]
    D0 = gb.reduce(D)[1]
    assert len(gb.polys) == 5 and sp.Poly(M, B).degree() == 5
    assert C0.free_symbols == D0.free_symbols == {B}
    assert gb.contains(C - C0) and gb.contains(D - D0)
    assert (
        sp.gcd(C0 - (B - sp.Rational(1, 4)) / 2, M) == 1 and sp.gcd(C0 - 2 * B, M) == 1
    )
    print("Quartic eliminant:", sp.together(M).as_numer_denom()[0])
    return M, B, C0, D0


def laurent():
    A, B, C, D, E, r = sp.symbols("A B C D E r")
    T = {3: 1, 1: A, 0: B, -1: C, -2: D, -3: E}

    def coeff(n, k):
        if n == 1:
            return T.get(k, 0)
        return sp.expand(sum(T[j] * coeff(n - 1, k - j) for j in T))

    for j in range(1, 8):
        T[-3 - j] = -coeff(2, -j) / 2
        assert coeff(2, -j) == 0
    p = A * C**2 + 2 * C * E + D**2
    q = B * C**2 - 2 * D * E
    assert sp.expand(2 * coeff(3, -1) - 3 * p) == 0
    assert sp.expand(2 * coeff(3, -2) + 3 * q) == 0
    assert sp.expand(2 * coeff(3, -4) + 3 * (C**2 * D + B * p - A * q)) == 0
    special = {D: C * r, B: -(r**3) - A * r, E: -C * (A + r**2) / 2}
    assert (
        sp.expand(
            8 * coeff(3, -3).subs(special) - C**2 * (3 * (3 * r**2 + A) ** 2 - 4 * C)
        )
        == 0
    )
    print("Four negative-coefficient identities checked.")


def fractional():
    """Work over Q(sqrt(-3))[x,y,s,b] modulo the monic quartic-parameter equation."""
    M, B, C0, D0 = quartic()
    K = sp.QQ.algebraic_field(sp.sqrt(-3))
    c = K.convert
    T = K.from_sympy((314828451840 + 476472471552 * sp.sqrt(-3)) / (2 * 150994944))
    a = [
        K.one,
        K.one,
        (c(33207559840) - c(1179648) * T) / c(87282533261),
        (c(9142619992576) - c(948436992) * T) / c(111808925107341),
        (c(35168631085056) - c(8204058624) * T) / c(4222117981434353),
        K.one / T,
    ]
    h = [K.one]
    for j in range(1, 9):
        h.append(
            sum(
                (
                    c(5 * i - 2 * j + 1) * a[i] * h[j - i]
                    for i in range(1, min(5, j) + 1)
                ),
                K.zero,
            )
            / c(2 * j - 1)
        )
    assert all(
        sum(
            (
                c(5 * i - 2 * j + 1) * a[i] * h[j - i]
                for i in range(max(j - 8, 0), min(5, j) + 1)
            ),
            K.zero,
        )
        == K.zero
        for j in range(1, 14)
    )
    R, x, y, s, b = ring("x,y,s,b", K)

    def lift(f):
        return sum((b**i * c(v) for (i,), v in sp.Poly(f, B).terms()), R.zero)

    H = [R.one, R.one, b, lift(C0), lift(D0)]
    mod = lift(M)

    def red(f):
        return f.rem(mod)

    def high(m, k):
        if m == 0:
            return R.one if k == 0 else R.zero
        return red(
            sum((v * high(m - 1, k - j) for j, v in enumerate(H) if j <= k), R.zero)
        )

    val = {
        (m, t + 1, 0): R.ground_new(u)
        for m, lead in [(2, a), (3, h)]
        for t, u in enumerate(lead)
    }

    def ij(key):
        m, j, k = key
        return 3 * j - m + k, j

    def force(key):
        """Subtract the remainder of higher terms modulo (t^2-s)^N."""
        m, j, k = key
        i, _ = ij(key)
        N = i - 2 * j
        lo = i // 2
        z = R.zero
        for d in range(N - lo, 3 * m - j + 1):
            p = val.get((m, j + d, k - d), R.zero)
            hi = lo + d
            r = sum((-1) ** (t - lo) * comb(hi, t) * comb(t, lo) for t in range(lo, N))
            z -= p * s**d * r
        return red(z)

    def support(m, k):
        return [
            (m, j, k) for j in range(-3 * m, 3 * m + 1) if 0 <= 3 * j - m + k <= 12 * m
        ]

    def equations(k):
        variables = []
        for m in (2, 3):
            for key in support(m, k):
                i, j = ij(key)
                if j == 3 * m:
                    val[key] = high(m, k) * val[m, j, 0]
                elif i == j == 0 or (m, i, j) == (3, 16, 6):
                    val[key] = R.zero
                elif j < k - m:
                    val[key] = force(key)
                else:
                    variables.append(key)
        n = len(variables)
        matrix = {}
        rhs = {}
        for l in range(k + 1):
            for p in support(2, l):
                i, j = ij(p)
                for q in support(3, k - l):
                    i2, j2 = ij(q)
                    d = i * j2 - i2 * j
                    if not d:
                        continue
                    ind = j + j2 - 1
                    row = matrix.setdefault(ind, [K.zero] * n)
                    if p in variables:
                        row[variables.index(p)] += c(d) * val[q].get(
                            (0, 0, 0, 0), K.zero
                        )
                    elif q in variables:
                        row[variables.index(q)] += c(d) * val[p].get(
                            (0, 0, 0, 0), K.zero
                        )
                    else:
                        rhs[ind] = rhs.get(ind, R.zero) - val[p] * val[q] * d
        inds = sorted(matrix)
        L = len(inds)
        # Row reduce [matrix | identity] to retain the operations on the polynomial RHS.
        A = [matrix[t] + [c(int(t == u)) for u in inds] for t in inds]
        rows, piv = DomainMatrix(A, (L, n + L), K).rref()
        assert all(v.is_ground for (m, j, k0), v in val.items() if not k0)
        for col, key in enumerate(variables):
            if col not in piv:
                val[key] = {(3, 8, 2): x, (3, 8, 3): y}[key]
        conditions = []
        for row, pivot in zip(rows.to_list(), piv):
            r = sum(
                (rhs.get(t, R.zero) * f for t, f in zip(inds, row[n:]) if f), R.zero
            )
            r -= sum(
                (
                    val[variables[j]] * row[j]
                    for j in range(n)
                    if j not in piv and row[j]
                ),
                R.zero,
            )
            r = red(r)
            if pivot < n:
                val[variables[pivot]] = r
            elif r:
                conditions.append(r)
        stats = (n, sum(i < n for i in piv), len(conditions))
        print("Layer", k, "unknowns, rank, conditions", stats)
        assert (
            stats
            == [(12, 12, 0), (13, 12, 0), (13, 12, 1), (12, 12, 1), (10, 10, 4)][k - 1]
        )
        return conditions

    def cs(cf):
        coeffs = cf.to_list()
        return (
            "("
            + "+".join(
                f"({x})" + ("*w" if len(coeffs) - 1 - i == 1 else "")
                for i, x in enumerate(coeffs)
                if x
            )
            + ")"
        )

    def singular(poly):
        return "+".join(
            cs(cf) + "".join(f"*{nm}^{e}" for nm, e in zip("xysb", mon) if e)
            for mon, cf in poly.terms()
        )

    polys = [mod]
    for k in range(1, 6):
        polys += equations(k)
    program = (
        "ring r=(0,w),(x,y,s,b,t),dp;\nminpoly=w*w+3;\noption(redSB);\nideal I=s*t-1,\n"
        + ",\n".join(map(singular, polys))
        + ";\nideal G=std(I);\nprint(size(G));print(G[1]);\nquit;\n"
    )
    result = subprocess.run(
        ["Singular", "-q"], input=program, capture_output=True, text=True, check=True
    )
    assert not result.stderr and result.stdout.split() == ["1", "1"], result
    print("Both square-root charts: saturated ideal has reduced basis {1}.")


def replay_140():
    """Only the rational elimination in Section 6 is used. Hide the optional Singular route."""
    source = Path(__file__).parent / "sources" / "niedbala-giraudin-2611.00717v1.zip"
    assert (
        sha256(source.read_bytes()).hexdigest()
        == "02a7bc0813c591a3e00fd7c23fb3ba7bb18d810e5f31c47cfebe83a2e11e9415"
    )
    with tempfile.TemporaryDirectory() as work, ZipFile(source) as archive:
        script = Path(work) / "verify_56_140.py"
        script.write_bytes(archive.read("anc/verify_56_140.py"))
        r = subprocess.run(
            [sys.executable, str(script)],
            env=dict(os.environ, PATH=work),
            cwd=work,
            text=True,
            capture_output=True,
            check=True,
        )
        assert not r.stderr and r.stdout.count("PASS  ") == 17, r
        assert (
            r.stdout.count("NOT CHECKED") == 1
            and "NOT CHECKED  second route" in r.stdout
        ), r
        assert "equals 840" in r.stdout and r.stdout.endswith("ALL CHECKS PASSED\n"), r
        print("17 checks in the (56,140) ancillary script. Rational route only.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    census()
    opposite()
    triple_split()
    laurent()
    fractional()
    replay_140()
