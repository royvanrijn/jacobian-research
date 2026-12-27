#!/usr/bin/env python3
"""Double-root trace identity, degree-144 coverage and triple-root compatibility."""

from fractions import Fraction as F
from math import gcd

import sympy as sp
from verify_total_degree_134 import options
from verify_total_degree_139 import splits


def double_root():
    # Use t = xi^b. After dividing q by G its leading ratio is fixed by the bracket.
    a, t = sp.symbols("a t")
    b = 2 * a - 1
    p = 1 + t
    q = 1 + 2 * a * t / (a - 1) + 2 * a**2 * t**2 / ((a - 1) * b)
    assert sp.cancel(a * t * p * sp.diff(q, t) - (p + b * t * sp.diff(p, t)) * q) == -1
    assert sp.cancel(q.subs(t, -1) + 1 / b) == 0
    assert sp.cancel(1 + b * q.subs(t, -1) ** 2 - (1 + 1 / b)) == 0
    print("Double-root scalar equation and second moment checked symbolically.")


def census():
    states = []
    for n in range(3, 49):
        if 144 % n:
            continue
        for m in range(2, n):
            if gcd(m, n) != 1:
                continue
            for a in range((29 + n) // n, 144 // (2 * n) + 1):
                b = 144 // n - a
                if b > a:
                    states.append((m, n, a, b))
    assert len(states) == 139
    rows = {
        (m, n, a, b): opts
        for m, n, a, b in states
        if (opts := options(m, n, a, 1, b, -1))
    }
    assert set(rows) == {(3, 4, 8, 28), (3, 4, 9, 27), (2, 3, 12, 36)}
    for (m, n, a, b), opts in rows.items():
        if a == 8:
            assert len(opts) == 5
            for s, j, part in opts:
                assert s == F(1, 4) and j == 0
                r = max(part)
                den = F(25, 7 * r - 1).denominator
                assert (3 * r % den == 0 or 4 * r % den == 0) == (r == 3)
                assert r in (3, 4, 6)
                if r == 3:
                    assert part in ((3, 1, 1, 1, 1), (3, 3, 1))
            continue
        assert sum(not s for s, j, part in opts) == 7
        for s, j, part in opts:
            if not s:
                assert max((j, *part)) == b - 3
    assert options(3, 4, 9, 1, 24, F(0)) == ((F(1, 3), 0, (6, 1, 1)),)
    assert options(2, 3, 12, 1, 33, F(0)) == (
        (F(1, 3), 0, (6, 1, 1, 1, 1, 1)),
        (F(1, 3), 0, (8, 1, 1, 1)),
        (F(1, 3), 0, (9, 1, 1)),
    )
    assert not options(3, 4, 9, 1, 27, F(0))
    assert set(options(2, 3, 12, 1, 36, F(0))) == {
        (F(1, 4), 0, (8, 1)),
        (F(1, 4), 0, (9,)),
        (F(2, 7), 1, (4, 1)),
        (F(1, 4), 24, (2, 1)),
        (F(1, 4), 24, (3,)),
    }
    assert not splits(12, 4, 1, -1)
    # The helper tests slopes strictly below 3. At 3 a split at (7,2) is allowed.
    assert not splits(7, 2, 1, -1)
    print("139 additional initial states. Five positive-slope rows at (12,36).")


def cube_faces():
    for h, L, r, value in [
        (1, 12, 8, F(19, 13)),
        (2, 6, 4, F(55, 19)),
        (1, 12, 9, F(57, 44)),
    ]:
        g = F(3) if h == 1 else F(5, 2)
        assert F(L, r) < g
        assert h * (5 * L - g) / (5 * r - 1) == value
        assert all(u * r % value.denominator for u in (2, 3))
    print("Three scalar cuts leave the two cube faces.")


def triple_root():
    t, A, B, c, d, e, w = sp.symbols("t A B c d e w")
    p = t**2 + A * t + B
    q = t**3 + c * t**2 + d * t + e
    D = sp.expand(3 * t * p * q.diff(t) - (p + 4 * t * p.diff(t)) * q)
    for i, v in [(4, c), (3, d), (2, e)]:
        term = D.coeff(t, i)
        assert term.coeff(v).is_number and term.coeff(v) != 0
        sol = sp.solve(term, v)[0]
        D = sp.expand(D.subs(v, sol))
        q = sp.expand(q.subs(v, sol))
    rel = 5 * A**4 - 36 * A**2 * B + 54 * B**2
    assert sp.expand(D.coeff(t, 1) - 4 * rel / 81) == 0
    k = D.coeff(t, 0)
    assert sp.expand(k + B * q.subs(t, 0)) == 0
    rem = sp.Poly(q**2, t).rem(sp.Poly(p, t)).as_expr()
    moment = sp.expand(
        q.subs(t, 0) ** 2 + 4 * (2 * rem.coeff(t, 0) - A * rem.coeff(t, 1))
    )
    G = 100 * w**2 - 60 * w + 3
    identity = sp.cancel(k**12 * G.subs(w, moment**5 / k**6))
    assert sp.rem(identity, rel, B) == 0
    print("Triple-root ratio polynomial:", G)

    # Primitive mate for t(t-1)^3(t-D)^3(t-E). Invert the discriminant factors and constant.
    D, E, l, m, Z = sp.symbols("D E l m Z")
    g = (t - 1) * (t - D)
    h = t - E
    H = t**2 + l * t + m
    rhs = sp.expand(
        (g * h - 5 * t * g.diff(t) * h + t * g) * H + 4 * t * g * h * H.diff(t)
    )
    nonzero = D * E * (1 - D) * (1 - E) * (D - E) * rhs.coeff(t, 0)
    gb = sp.groebner(
        [rhs.coeff(t, i) for i in range(1, 6)] + [Z * nonzero - 1],
        Z,
        l,
        m,
        E,
        D,
        domain=sp.QQ,
    )
    M = D**4 - 6 * D**3 + 13 * D**2 - 6 * D + 1
    E0 = (2 * D**3 - 14 * D**2 + 31 * D - 7) / 9
    assert gb.contains(M) and gb.contains(E - E0)
    U = (1 - E0) ** 2
    V = D**2 * (D - E0) ** 2
    # Cancellation would require G(w)=G(-V*w/U)=0.
    res = sp.resultant(G, 100 * V**2 * w**2 + 60 * V * w * U + 3 * U**2, w)
    assert sp.gcd(res, M) == 1
    print("The two triple-root moments cannot cancel.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    double_root()
    census()
    triple_root()
    cube_faces()
