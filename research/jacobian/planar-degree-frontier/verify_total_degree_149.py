#!/usr/bin/env python3
"""The two degree-144 cube cases, final small system, and F7/F8 admission data."""

import subprocess
import sys
import tempfile
from fractions import Fraction as F
from hashlib import sha256
from math import gcd
from pathlib import Path
from zipfile import ZipFile

import sympy as sp
from verify_total_degree_134 import options


def faces():
    assert options(2, 3, 9, 1, 24, F(1, 4)) == (
        (F(1, 3), 0, (6, 1, 1)),
        (F(1, 3), 0, (8,)),
    )
    assert set(options(2, 3, 21, 4, 9, F(1, 4))) == {
        (F(1, 2), 0, (6, 1, 1, 1)),
        (F(1, 2), 0, (8, 1)),
        (F(1, 2), 1, (6, 1, 1)),
        (F(1, 2), 1, (8,)),
        (F(1, 2), 6, (1, 1, 1)),
        (F(1, 2), 8, (1,)),
        (F(9, 16), 5, (1,)),
    }
    for L, g, h, r, s, d in [
        (3, 2, 1, 8, F(1, 3), 20),
        (F(3, 4), F(7, 4), 4, 5, F(1, 12), 40),
    ]:
        assert F(5 * L - g, 5 * r - 1) == s
        Bdeg = F(9 * g, L)
        j = L + g + F(9 + Bdeg, 4) * (h == 4)
        assert j == d // 4 and 9 + Bdeg + j == d
        assert (24 // gcd(24, d)) % 3 == 0
    assert F(13, 29).denominator == 29
    print("Both cube continuations, scalar weights and mate degrees checked.")


def later_census():
    states = []
    for n in range(3, 150 // 3 + 1):
        for m in range(2, n):
            if gcd(m, n) != 1:
                continue
            for a in range((29 + n) // n, 150 // (2 * n) + 1):
                for b in range(a + 1, 150 // n - a + 1):
                    if 144 < n * (a + b) <= 150:
                        states.append((m, n, a, b))
    rows = {
        (m, n, a, b): opts
        for m, n, a, b in states
        if (opts := options(m, n, a, 1, b, -1))
    }
    assert len(states) == 346 and sum(n * (a + b) < 150 for m, n, a, b in states) == 208
    assert set(rows) == {(2, 7, 6, 15), (3, 7, 6, 15), (2, 3, 10, 40), (2, 3, 15, 35)}
    assert rows[2, 7, 6, 15] == ((F(1, 3), 0, (4, 1)),)
    assert rows[3, 7, 6, 15] == ((F(1, 3), 0, (5,)),)
    assert rows[2, 3, 15, 35] == ((F(2, 5), 0, (5, 1, 1)),)
    rows150 = rows[2, 3, 10, 40]
    assert len(rows150) == 59 and all(
        max((j, *part)) == 30 for s, j, part in rows150 if not s
    )
    assert {(s, j, part) for s, j, part in rows150 if s} == {
        (F(1, 5), 0, (5, 2, 1)),
        (F(1, 5), 0, (6, 1, 1)),
        (F(1, 5), 0, (6, 2)),
        (F(1, 7), 33, (1,)),
    }
    assert options(2, 3, 10, 1, 30, F(0)) == ((F(1, 4), 2, (6, 1)),)
    for L, g, h, r in [
        (F(5, 2), F(3, 2), 2, 5),
        (10, 4, 1, 5),
        (10, 4, 1, 6),
        (30, 6, 1, 9),
        (10, 3, 1, 6),
    ]:
        den = F(h * (5 * L - g), 5 * r - 1).denominator
        assert F(L, r) < g and all(u * r % den for u in (2, 3))
    assert options(2, 3, 16, 5, 6, F(1, 5)) == ((F(3, 10), 0, (3,)),)
    assert options(2, 3, 23, 10, 3, F(3, 10)) == ((F(3, 4), None, ()),)
    print("New initial states through 150:", len(states))
    print("Two rows through 149, F7 and F8. Two additional anchors at 150.")


def leading():
    a, b, c, z = sp.symbols("a b c z")
    p = [1, a, b, c]
    q = [1]
    eq = []
    for k in range(1, 8):
        v = sp.expand(
            sum(
                (5 * i - 2 * k + 1) * p[i] * q[k - i]
                for i in range(1, min(3, k) + 1)
                if k - i <= 5
            )
        )
        if k <= 5:
            q.append(sp.expand(v / (2 * k - 1)))
        else:
            eq.append(sp.factor(v))
    assert sp.groebner([*eq, a, z * c - 1], z, c, b, a, domain=sp.QQ).contains(
        sp.Integer(1)
    )
    gb = sp.groebner([*eq, a - 1, z * c - 1], z, c, b, a, domain=sp.QQ)
    assert gb.contains(25 * b - 8) and gb.contains(375 * c - 16)
    sub = {a: 1, b: sp.Rational(8, 25), c: sp.Rational(16, 375)}
    p, q = [[sp.sympify(v).subs(sub) for v in group] for group in (p, q)]
    assert q[-1] != 0
    return p, q


def small_system():
    """Positive t-coefficients of w^3, w^2, w and 1, in descending order."""
    t = sp.Symbol("t")
    p, q = leading()
    A = sum(e * t ** (i + 1) for i, e in enumerate(p))
    H = sum(e * t ** (i + 1) for i, e in enumerate(q))
    assert sp.expand(2 * A * H.diff(t) - 3 * A.diff(t) * H) == -t

    def linear(expr, unknowns):
        lhs = sp.Poly(expr, t).all_coeffs()[:-1]
        mat, rhs = sp.linear_eq_to_matrix(lhs, unknowns)
        assert not mat.free_symbols
        R, pivots = mat.row_join(sp.eye(mat.rows)).rref()
        transformed = R[:, mat.cols :] * rhs
        sol = {}
        conditions = []
        for i, j in enumerate(pivots):
            if j >= len(unknowns):
                conditions.append(sp.expand(transformed[i]))
            else:
                sol[unknowns[j]] = sp.expand(
                    transformed[i]
                    - sum(
                        R[i, k] * v for k, v in enumerate(unknowns) if k not in pivots
                    )
                )
        print("Rows, columns, rank:", mat.rows, mat.cols, len(sol))
        return sol, conditions

    def poly(name, n):
        coeff = list(sp.symbols(name + "0:" + str(n)))
        return sum(t**i * u for i, u in enumerate(coeff)), coeff

    B, b = poly("b", 5)
    K, k = poly("k", 7)
    B += 2 * p[-1] * t**5
    K += 3 * q[-1] * t**7
    f = 2 * A * K.diff(t) + B * H.diff(t) - 2 * A.diff(t) * K - 3 * B.diff(t) * H
    sol, conditions = linear(f, k + b)
    assert k[4] not in sol
    B, K = [sp.expand(P.subs(sol)) for P in (B, K)]
    L, l = poly("l", 8)
    D, d = poly("d", 5)  # derivative of constant row in first output
    L += 3 * q[-1] * t**8
    D += 6 * p[-1] * t**5
    f = (
        2 * A * L.diff(t)
        + B * K.diff(t)
        - A.diff(t) * L
        - 2 * B.diff(t) * K
        - 3 * D * H
    )
    sol, rest = linear(f, l + d)
    conditions.extend(rest)
    L, D = [sp.expand(P.subs(sol)) for P in (L, D)]
    M, m = poly("m", 8)  # derivative of constant row in second output
    M += 9 * q[-1] * t**8
    f = 2 * A * M + B * L.diff(t) - B.diff(t) * L - 2 * D * K
    sol, rest = linear(f, m)
    conditions.extend(rest)
    M = sp.expand(M.subs(sol))
    conditions.extend(sp.Poly(B * M - D * L, t).all_coeffs()[:-1])
    equations = [sp.expand(e.subs(k[4], 0)) for e in conditions]
    equations = [e for e in equations if e != 0]
    names = sorted(set().union(*(e.free_symbols for e in equations)), key=str)
    assert len(equations) == 15 and names == b[2:] + d[1:]
    strings = [
        str(sp.Poly(e).clear_denoms()[1].as_expr()).replace("**", "^")
        for e in equations
    ]
    program = (
        "ring r=0,("
        + ",".join(map(str, names))
        + "),dp;\noption(redSB);\nideal I=\n"
        + ",\n".join(strings)
        + ";\nideal G=std(I);\nprint(size(G));print(G[1]);\nquit;\n"
    )
    check = subprocess.run(
        ["Singular", "-q"], input=program, capture_output=True, text=True, check=True
    )
    assert not check.stderr and check.stdout.split() == ["1", "1"], check
    print("Fifteen equations in seven unknowns give the unit ideal.")


def replay_147():
    source = Path(__file__).parent / "sources" / "niedbala-giraudin-2611.00896v1.zip"
    assert (
        sha256(source.read_bytes()).hexdigest()
        == "2e4530de1e7fc19e615206bf56fbf565ba01c6058dafe0844876a13a0392aee4"
    )
    with tempfile.TemporaryDirectory() as work, ZipFile(source) as archive:
        script = Path(work) / "verify_F7F8.py"
        script.write_bytes(archive.read("anc/verify_F7F8.py"))
        r = subprocess.run(
            [sys.executable, str(script)],
            cwd=work,
            text=True,
            capture_output=True,
            check=True,
        )
        assert not r.stderr and r.stdout.count("[ok]") == 34, r
        assert all(f"{name}: 1 is a combination" in r.stdout for name in ("F7", "F8"))
        assert "ALL CHECKS PASSED (34 checks" in r.stdout
        print("All 34 F7/F8 checks passed, including both exact ideal certificates.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    faces()
    later_census()
    small_system()
    replay_147()
