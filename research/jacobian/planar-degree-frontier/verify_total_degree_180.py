#!/usr/bin/env python3
"""Census from 180 through 185, two approximate-root reductions and shifted layers."""

from fractions import Fraction as F
from math import comb, gcd

import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_total_degree_134 import options, partitions
from verify_total_degree_167 import scalar_embedding, singular, ss


def splits(a, b):
    """First genuine regular split with integral exponent lattice, after slope one."""
    out = set()
    for j in range(b):
        for d in range(b - j + 1, a):
            r = F(d, b - j)
            if r * b >= a:
                break
            gap = r.denominator
            for P in partitions((b - j) // gap, (b - j) // gap):
                if gap * len(P) + bool(j) < 2:
                    continue
                if any(
                    l and (l * (r - 1) / (a - b * r)).denominator == 1 for l in (j, *P)
                ):
                    out.add((r, j, P))
    return out


def line(a, b):
    """Overestimate the possibilities for nonconstant restriction to the centered line."""
    if a > 2 * b:
        return True
    return any(j == 0 or line(int(a - (b - j) * s), j) for s, j, P in splits(a, b))


def chains(m, n, a, b, previous, divisor):
    """Follow only the zero root, carrying the common divisor on earlier faces."""
    for s, j, P in options(m, n, a, 1, b, previous):
        assert s > 0 and j is not None
        X = a - s * (b - j)
        assert X.denominator == 1
        k = int(X)
        g = 1 / s - 1
        L = a / s - b
        h = s.numerator
        assert (h * L).denominator == 1 and k > 0
        if gcd(k, *P, int(h * L)) == 1 and any(
            r * g > L
            and all(
                (u * r) % (h * ((m + n) * L - g) / ((m + n) * r - 1)).denominator
                for u in (m, n)
            )
            for r in P
        ):
            continue
        q = (g / L).denominator
        if divisor % q:
            continue
        state = (a, b, s, j, P)
        if j > k:
            for chain in chains(m, n, k, j, s, gcd(divisor, j, *P)):
                yield (state, *chain)
        else:
            yield (state,)


def starts(deg):
    for n in range(3, deg // 3 + 1):
        if deg % n:
            continue
        for m in range(2, n):
            if gcd(m, n) != 1:
                continue
            for a in range((29 + n) // n, (deg // n + 1) // 2):
                yield m, n, a, deg // n - a


def census():
    for degree, count in enumerate((282, 0, 126, 80, 102, 109), 180):
        rows = list(starts(degree))
        assert len(rows) == count
        if degree > 180:
            assert not any(options(m, n, a, 1, b, -1) for m, n, a, b in rows)
    first = []
    paths = set()
    for m, n, a, b in starts(180):
        op = options(m, n, a, 1, b, -1)
        if not op:
            continue
        first.append(len(op))
        groups = {(b,)}
        for s, j, P in op:
            if not s:
                group = tuple(sorted((d for d in (j, *P) if d), reverse=True))
                assert group[0] > a > group[1]
                groups.add(group)
        for group in groups:
            if not all(line(a, t) for t in group[1:]):
                continue
            for chain in chains(m, n, a, group[0], 0, gcd(a, *group)):
                paths.add((m, n, a, group, chain))
    assert first == [327, 253, 59, 68, 2, 3, 2, 18, 1, 7, 2, 2, 7]
    assert sum(first) == 751

    def path(m, n, a, group, *spec):
        A, B = a, group[0]
        chain = []
        for d, P in spec:
            j = B - d * sum(P)
            chain.append((A, B, F(1, d), j, P))
            A, B = A - sum(P), j
        return (m, n, a, group, tuple(chain))

    assert paths == {
        *(
            path(2, 3, 10, (50,), (6, (5,)), (5, P))
            for P in ((2, 1, 1), (2, 2), (3, 1))
        ),
        path(2, 3, 12, (33, 6, 6, 3), (3, (8, 1, 1, 1))),
        path(2, 3, 12, (36, 4, 4, 4), (4, (9,))),
        path(2, 3, 12, (42, 6), (6, (3,)), (3, (8,))),
        path(2, 3, 12, (44, 4), (4, (7, 1, 1, 1, 1))),
        path(2, 3, 15, (45,), (4, (11,))),
        path(2, 3, 15, (45,), (4, (3,)), (3, (8, 1, 1, 1))),
        path(2, 3, 15, (42, 3), (3, (8, 1, 1, 1, 1, 1, 1))),
        path(3, 4, 12, (33,), (3, (11,))),
        path(3, 5, 9, (24, 3), (3, (7, 1))),
        path(4, 5, 6, (30,), (6, (4, 1))),
        path(4, 5, 8, (28,), (4, (5, 1, 1))),
    }
    assert not splits(12, 3) and not splits(5, 1)
    assert splits(7, 2) == {(3, 1, (1,)), (3, 0, (1, 1))}
    assert splits(9, 3) == {(F(5, 2), 1, (1,))}
    print("699 initial states, 751 initial options at 180 and 14 paths checked.")


def three_branches():
    a, b, c, d, e, _t = sp.symbols("a b c d e t")
    A = [1, a, b, c, d, e]
    B = [1]
    eq = []
    for k in range(1, 11):
        z = sp.expand(
            sum(
                (9 * i - 4 * k - 1) * A[i] * B[k - i]
                for i in range(max(1, k - 6), min(k, 5) + 1)
            )
        )
        if k <= 6:
            B.append(z / (4 * k + 1))
        else:
            eq.append(sp.primitive(z)[1])
    program = f"""ring r=0,(a,b,c,d,e,t),dp;
option(redSB);
ideal I={",".join(map(ss, eq))},e*t-1,8*c*e-3*d^2;
ideal G0=std(I+ideal(a));print(size(G0));print(G0[1]);
ideal G1=std(I+ideal(a-1));print(size(G1));print(G1[1]);
"""
    assert singular(program) == ["1", "1", "1", "1"]
    print("Three branches force an impossible relation on the scalar face.")


def two_branches():
    r, w = sp.symbols("r w")
    a, b, c, d, e, f, g, t, k = sp.symbols("a b c d e f g t k")
    A = w**8 + a * w**6 * r + b * w**4 * r**2 + c * w**2 * r**3
    B = w**10 + d * w**8 * r + e * w**6 * r**2 + f * w**4 * r**3 + g * w**2 * r**4

    def jac(X, Y):
        return sp.expand(X.diff(r) * Y.diff(w) - Y.diff(r) * X.diff(w))

    J = jac(A, B)
    assert J.coeff(r, 6) == -2 * c * g * w**3
    eq = [J.coeff(r, i).subs(w, 1) for i in range(6)]
    U = A.diff(w) - 2 * c * w * r**3
    V = B.diff(w) + k * r**3 * w**3 - 2 * g * r**4 * w
    odd = jac(A, V) + jac(U, B)
    system = eq + [t * g * c - 1]
    assert sp.groebner(
        system + [a], t, g, f, e, d, c, b, a, order="grevlex", domain=sp.QQ
    ).contains(sp.Integer(1))
    assert sp.groebner(
        system + [a - 1] + [odd.coeff(r, i).subs(w, 1) for i in range(7)],
        t,
        k,
        g,
        f,
        e,
        d,
        c,
        b,
        a,
        order="grevlex",
        domain=sp.QQ,
    ).contains(sp.Integer(1))
    G = sp.groebner(system + [a - 1], t, g, f, e, d, c, b, a, order="lex", domain=sp.QQ)
    M = sp.Poly(G[-2], b).clear_denoms()[1]
    assert (
        M.is_irreducible and M.degree() == 5 and M.LC() % 137 and M.eval(52) % 137 == 0
    )
    coeff = []
    for z in [a, b, c, d, e, f, g]:
        pol = G.reduce(z)[1]
        assert pol.free_symbols <= {b}
        v = pol.subs(b, 52)
        coeff.append(int(sp.numer(v)) * pow(int(sp.denom(v)), -1, 137) % 137)
        assert all(sp.denom(x) % 137 for x in sp.Poly(pol, b).all_coeffs())
    print("Two branches, first correction and quintic specialization checked.")
    even_reduction(137, coeff)


def even_reduction(p, coeff):
    K = sp.GF(p)
    a, b, c, d, e, f, g = map(K, coeff)

    R, *gs = ring(",".join("x" + str(i) for i in range(10)), K)
    forms = {
        (u, i, 0): R.ground_new(x)
        for u, F in [(4, [1, a, b, c]), (5, [1, d, e, f, g])]
        for i, x in enumerate(F)
    }

    def support(u, k):
        return [(u, i, k) for i in range(u - k + 1) if i < u] if 0 <= k < u else []

    def jac(k):
        return [
            (x, y, i + j - 1, K(i * (5 - l2) - j * (4 - l)))
            for l in range(k + 1)
            for l2 in [k - l]
            for x in support(4, l)
            for i in [x[1]]
            for y in support(5, l2)
            for j in [y[1]]
            if i + j
        ]

    J = -c * g
    for i in range(7):
        assert sum(
            (forms[x] * forms[y] * d for x, y, j, d in jac(0) if j == i), R.zero
        ) == R.ground_new(J if i == 6 else 0)
    eq = []
    h = [R.zero, R.zero]
    weights = []
    free = []
    for k in range(1, 8):
        var = support(4, k) + support(5, k)
        n = len(var)
        m = 8 - k - int(k >= 2)
        M = [[K.zero] * n for _ in range(m)]
        rhs = [R.zero] * (8 - k)
        for x, y, j, z in jac(k):
            if not z or j >= m:
                continue
            if x in var:
                M[j][var.index(x)] += z * forms[y].get(R.zero_monom, K.zero)
            elif y in var:
                M[j][var.index(y)] += z * forms[x].get(R.zero_monom, K.zero)
            else:
                rhs[j] -= z * forms[x] * forms[y]
        mat = [M[i] + [K(int(i == j)) for j in range(m)] for i in range(m)]
        red, piv = DomainMatrix(mat, (m, m + n), K).rref()
        for i, x in enumerate(var):
            if i not in piv:
                forms[x] = gs[len(free)]
                free.append(x)
                weights.append(k)
        for l, row in zip(piv, red.to_list()):
            r = sum((rhs[i] * y for i, y in enumerate(row[n:])), R.zero) - sum(
                (
                    forms[x] * v
                    for i, (x, v) in enumerate(zip(var, row))
                    if i not in piv
                ),
                R.zero,
            )
            if l < n:
                forms[var[l]] = r
            elif r:
                eq.append(r)
        if k >= 2:
            h.append(
                sum(
                    (
                        forms[x] * forms[y] * (-d / J)
                        for x, y, j, d in jac(k)
                        if j == 7 - k
                    ),
                    R.zero,
                )
            )

    assert weights == [1, 1, 2, 2, 3]
    # Remove the free multiple of the first polynomial, then impose regularity.
    eq.append(forms[5, 0, 1])
    eq += [forms[4, 2, 2] + c * h[2], forms[4, 1, 3] + c * h[3] + forms[4, 2, 1] * h[2]]
    assert len(eq) == 7
    for a in eq:
        ws = {sum(i * j for i, j in zip(weights, key)) for key in a}
        assert len(ws) <= 1

    prog = (
        f"ring r={p},("
        + ",".join(map(str, gs[: len(weights)]))
        + "),wp("
        + ",".join(map(str, weights))
        + ");\nideal I="
        + ",".join(ss(r) for r in eq)
        + ";\nideal G=std(I);print(dim(G));print(vdim(G));\n"
    )
    assert singular(prog) == ["0", "8"]
    print("The normalized quartic and quintic have an obstruction modulo 137.")


def shifted_layers():
    sol, A, B = scalar_embedding()
    K = sp.GF(191)

    def c(x):
        return K.convert(sp.numer(x)) / K.convert(sp.denom(x))

    Hval = 8
    A = [c(sp.sympify(v).subs(sol)) for v in A]
    B = [c(sp.sympify(v).subs(sol)) for v in B]
    assert all(
        sum(
            (
                c(8 * i - 3 * j + 1) * A[i] * B[j - i]
                for i in range(max(j - 7, 0), min(4, j) + 1)
            ),
            K.zero,
        )
        == K.zero
        for j in range(1, 12)
    )
    x = sp.Symbol("x")
    a, b = [
        sp.Poly(sum(int(v) * x**j for j, v in enumerate(G)), x, modulus=191)
        for G in [A, B]
    ]
    trace = 1 + 5 * sum(
        (b * b * sp.Poly(x**i, x, modulus=191)).rem(a).nth(i) for i in range(4)
    )
    assert trace % 191 == 176
    assert (3 * int(A[2]) * int(A[4]) - int(A[3]) ** 2) % 191 == 167
    R, *gs = ring("x0,x1,x2,x3,u,c,h", K)
    weights = (1, 3, 4, 5, 1, 5, 1)
    h = gs[-1]

    def degree(mon):
        return sum(i * j for i, j in zip(weights, mon))

    stats = []
    vals = {
        (m, 2 * j + 1, 0): R.ground_new(u)
        for m, v in [(3, A), (5, B)]
        for j, u in enumerate(v)
    }
    H = [R.one, R.one, R.ground_new(c(Hval))]
    free = []

    # u is the quadratic coefficient. The shift c appears only in the bracket.
    def force(key):
        m, j, k = key
        s = R.zero
        for d in range(1, min(3 * m - j, k) + 1):
            s -= vals.get((m, j + d, k - d), R.zero) * comb(j + d, j) * gs[4] ** d
        return s

    conditions = []

    def hi(m, k):
        if not m:
            return R.one if not k else R.zero
        return sum((hi(m - 1, k - j) * v for j, v in enumerate(H) if j <= k), R.zero)

    def ij(u):
        m, j, k = u
        return (5 * j - m + k) // 2, j

    def support(m, k):
        return [
            (m, j, k)
            for j in range(3 * m + 1)
            if (5 * j - m + k) % 2 == 0 and 0 <= 5 * j - m + k <= 18 * m
        ]

    def layer(k):
        variables = []
        for m in (3, 5):
            for key in support(m, k):
                i, j = ij(key)
                if j == 3 * m:
                    vals[key] = hi(m, k // 2) * vals[m, j, 0] * h**k
                elif i == j == 0 or key == (5, 9, 2):
                    vals[key] = R.zero
                elif i > 3 * j:
                    vals[key] = force(key)
                else:
                    variables.append(key)
        n = len(variables)
        M = {}
        rhs = {0: gs[5]} if k == 5 else {}
        for l in range(k + 1):
            for x in support(3, l):
                i, j = ij(x)
                for y in support(5, k - l):
                    a, b = ij(y)
                    D = c(i * b - j * a)
                    if not D:
                        continue
                    r = j + b - 1
                    row = M.setdefault(r, [K.zero] * n)
                    if x in variables:
                        row[variables.index(x)] += D * vals[y].get(R.zero_monom, K.zero)
                    elif y in variables:
                        row[variables.index(y)] += D * vals[x].get(R.zero_monom, K.zero)
                    else:
                        rhs[r] = rhs.get(r, R.zero) - vals[x] * vals[y] * D
        inds = sorted(M)
        L = len(inds)
        A = [M[t] + [c(int(t == u)) for u in inds] for t in inds]
        # Row operations on the identity block record their effect on the RHS.
        rows, piv = DomainMatrix(A, (L, n + L), K).rref()
        f = []
        for j, key in enumerate(variables):
            if j not in piv:
                vals[key] = gs[len(free)]
                free.append(key)
                f.append(key)
        C = []
        for row, pivot in zip(rows.to_list(), piv):
            r = sum(
                (rhs.get(t, R.zero) * v for t, v in zip(inds, row[n:]) if v), R.zero
            )
            r -= sum(
                (
                    vals[x] * v
                    for j, (x, v) in enumerate(zip(variables, row))
                    if j not in piv and v
                ),
                R.zero,
            )
            if pivot < n:
                vals[variables[pivot]] = r
            elif r:
                C.append(r)
        conditions.extend(C)
        assert all(degree(mon) == k for f in C for mon in f)
        stats.append((n, L, len(f), len(C)))

    for k in range(1, 13):
        layer(k)
    assert free == [(5, 14, 1), (5, 14, 3), (5, 13, 4), (5, 14, 5)]
    assert len(conditions) == 26
    program = f"""ring r=191,(x0,x1,x2,x3,u,c,h),wp(1,3,4,5,1,5,1);
option(redSB);
ideal I={",".join(ss(r) for r in conditions)};
ideal G=std(I);
print(dim(G));print(vdim(G));print(size(G));
"""
    assert singular(program) == ["0", "1562", "234"]
    print("Shifted 12-layer obstruction checked modulo 191.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    census()
    three_branches()
    two_branches()
    shifted_layers()
