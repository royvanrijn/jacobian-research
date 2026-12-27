#!/usr/bin/env python3
"""The nine-sheet terminal calculation and the 151--164 continuation."""

from fractions import Fraction as F
from math import gcd

import sympy as sp
from verify_total_degree_134 import options


def terminal():
    # Secondary and scalar ties of the square face
    assert options(2, 3, 16, 5, 6, F(1, 5)) == ((F(3, 10), 0, (3,)),)
    assert options(2, 3, 23, 10, 3, F(3, 10)) == ((F(3, 4), None, ()),)
    E = F(23, 10) - 3 * F(3, 4)
    assert (2 * E, 3 * E) == (F(1, 10), F(3, 20))
    assert 5 * 2 * 6 + 5 * 4 + 20 == 100
    assert 5 * 2 * 6 // 20 == 3 and 3 * E * 20 == 3
    assert -2 * 9 + 3 * 2 + 20 * 2 == 28
    t, A, B, D, L = sp.symbols("t A B D L")
    p = t**6 + A * t**4 + B * t**2 + D
    h = t**3 + A * t / 2
    expansion = sp.expand(
        sum(
            sp.binomial(sp.Rational(3, 2), j) * t ** (9 - 6 * j) * (p - t**6) ** j
            for j in range(5)
        )
    )
    q = sum(c for c in expansion.as_ordered_terms() if c.as_coeff_exponent(t)[1] >= 0)
    rem = sp.rem(q - L * h**3, p, t)
    U = B - A**2 / 4
    assert sp.expand(rem.coeff(t, 5) - U * (L + sp.Rational(1, 2))) == 0
    assert sp.expand(rem.coeff(t, 3) - (A * U / 2 + D) * (L + sp.Rational(1, 2))) == 0
    assert sp.expand(rem.subs(L, -sp.Rational(1, 2)) - 3 * t * U**2 / 8) == 0
    p0, q0 = [sp.expand(r.subs(B, A**2 / 4)) for r in (p, q)]
    assert sp.expand(p0 - h**2 - D) == 0
    assert sp.expand(q0 - h**3 - 3 * D * h / 2) == 0
    assert (
        sp.expand(2 * p0 * q0.diff(t) - 3 * p0.diff(t) * q0 - 3 * D**2 * h.diff(t)) == 0
    )
    print(
        "Three order-three poles. The scalar divisibility would force a nonconstant bracket."
    )


def census():
    states = []
    for n in range(3, 164 // 3 + 1):
        for m in range(2, n):
            if gcd(m, n) != 1:
                continue
            for a in range((29 + n) // n, 164 // (2 * n) + 1):
                for b in range(a + 1, 164 // n - a + 1):
                    if 150 < n * (a + b) <= 164:
                        states.append((m, n, a, b))
    rows = {
        (m, n, a, b): opts
        for m, n, a, b in states
        if (opts := options(m, n, a, 1, b, -1))
    }
    assert len(states) == 974 and len(rows) == 8
    split = rows.pop((3, 4, 8, 32))
    assert len(split) == 51 and all(not s for s, j, p in split)
    for _, j, part in split:
        roots = sorted([j, *part], reverse=True)
        assert roots[0] in (24, 28) and roots[1] < 8
    assert options(3, 4, 8, 1, 24, F(0)) == ((F(1, 4), 0, (6,)),)
    assert {
        p for s, j, p in options(3, 4, 8, 1, 28, F(0)) if (s, j) == (F(1, 4), 0)
    } == {(3, 1, 1, 1, 1), (3, 3, 1), (4, 1, 1, 1), (4, 3), (6, 1)}
    assert len(options(3, 4, 8, 1, 28, F(0))) == 5
    assert rows == {
        (2, 3, 12, 40): ((F(5, 19), 21, (1,)),),
        (2, 3, 13, 39): ((F(4, 13), 0, (3,)),),
        (3, 4, 10, 30): ((F(3, 10), 0, (2, 1)),),
        (3, 5, 6, 26): ((F(1, 6), 20, (1,)),),
        (7, 10, 4, 12): ((F(1, 4), 0, (3,)),),
        (2, 3, 12, 42): ((F(1, 6), 24, (3,)), (F(1, 6), 30, (2,))),
        (2, 3, 15, 39): ((F(1, 3), 0, (12, 1)),),
    }
    for (m, n, a, b), opts in rows.items():
        if (a, b) in [(12, 42), (4, 12)]:
            continue
        ((s, j, part),) = opts
        k = a - s * (b - j)
        r = max(k, *part)
        L = a / s - b
        g = 1 / s - 1
        assert gcd(int(k), *part) == 1 and L < r * g
        hs = s.numerator * ((m + n) * L - g) / ((m + n) * r - 1)
        if a == 13:
            assert hs == 4
        else:
            assert all(u * r % hs.denominator for u in (m, n))
    assert options(2, 3, 10, 1, 30, F(1, 6)) == ((F(1, 4), 2, (6, 1)),)
    assert set(options(2, 3, 9, 1, 24, F(1, 6))) == {
        (F(1, 3), 0, (6, 1, 1)),
        (F(1, 3), 0, (8,)),
    }
    print(
        "974 additional initial states. Eight rows, three secondary lists and all direct scalar cuts checked."
    )


def moment():
    # One of the two conjugate degree-132 leading solutions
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
    b = [K.one]
    for j in range(1, 9):
        b.append(
            sum(
                (
                    c(5 * i - 2 * j + 1) * a[i] * b[j - i]
                    for i in range(1, min(5, j) + 1)
                ),
                K.zero,
            )
            / c(2 * j - 1)
        )
    t = sp.Symbol("t")
    A = sp.Poly.from_list(list(reversed(a)), t, domain=K)
    B = sp.Poly.from_list(list(reversed(b)), t, domain=K)
    assert A * B + 3 * sp.Poly(t, t, domain=K) * A.diff() * B - 2 * sp.Poly(
        t, t, domain=K
    ) * A * B.diff() == sp.Poly(1, t, domain=K)
    M = 1 + 3 * sum(
        (B * B * sp.Poly(t**k, t, domain=K)).rem(A).nth(k) for k in range(5)
    )
    assert sp.simplify(M - sp.Rational(134, 39) + 6 * sp.sqrt(-3) / 13) == 0
    print("The 16-sheet second moment is", sp.simplify(M))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    terminal()
    census()
    moment()
