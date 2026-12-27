#!/usr/bin/env python3
"""The five degree-165 rows, multi-root moments and the (99,165) equations."""

from fractions import Fraction as F
from math import comb, gcd
from subprocess import run

import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_total_degree_134 import options


def census():
    states = []
    for degree in (165, 166, 167):
        for n in range(3, degree // 3 + 1):
            if degree % n:
                continue
            for m in range(2, n):
                if gcd(m, n) != 1:
                    continue
                for a in range((29 + n) // n, (degree // n + 1) // 2):
                    states.append((m, n, a, degree // n - a))
    assert len(states) == 201 and all(n * (a + b) == 165 for m, n, a, b in states)
    rows = {r: cuts for r in states if (cuts := options(*r[:3], 1, r[3], -1))}
    assert {r: len(cuts) for r, cuts in rows.items()} == {
        (2, 3, 10, 45): 15,
        (2, 3, 11, 44): 67,
        (2, 3, 15, 40): 2,
        (3, 5, 9, 24): 1,
        (4, 5, 9, 24): 1,
    }
    zero = []
    passed = set()
    rejected = set()
    for (m, n, a, b), cuts in rows.items():
        for s, j, P in cuts:
            if not s:
                assert a == 11
                zero.append(sorted([j, *P], reverse=True))
                continue
            k = a - s * (b - j)
            assert k.denominator == 1 and k > 0 and gcd(int(k), *P) == 1
            r = max(k, *P)
            L = a / s - b
            g = 1 / s - 1
            assert g * r > L
            z = s.numerator * ((m + n) * L - g) / ((m + n) * r - 1)
            if m * r % z.denominator and n * r % z.denominator:
                rejected.add((m, a, s, r, z))
            else:
                passed.add((m, a, s, j, P))
    assert rejected == {
        (2, 10, F(1, 5), 5, F(7, 8)),
        (2, 10, F(1, 8), 7, F(84, 17)),
        (2, 11, F(1, 7), 9, F(159, 44)),
        (2, 11, F(2, 11), 9, F(39, 11)),
        (2, 15, F(1, 3), 10, F(23, 49)),
        (4, 9, F(1, 3), 6, F(25, 53)),
    }
    assert len(zero) == 65 and all(r[0] == 33 and r[1] < 11 for r in zero)
    assert options(2, 3, 11, 1, 33, F(0)) == ((F(1, 4), 1, (8,)),)
    pairs = {
        (2, 0),
        (3, 0),
        (4, 0),
        (0, 1),
        (1, 1),
        (2, 1),
        (3, 1),
        (0, 2),
        (1, 2),
        (0, 3),
    }
    assert passed == {
        (2, 10, F(1, 5), 0, (3,) * l + (2,) * k + (1,) * (9 - 3 * l - 2 * k))
        for k, l in pairs
    } | {(3, 9, F(1, 3), 0, (7, 1))}
    print("201 initial states, five rows and all scalar cuts checked.")


def scalar_moments():
    x, a, b, d, z = sp.symbols("x a b d z")
    p = x**6 + a * x**4 + b * x**2 + d
    top = sp.expand(
        sum(
            sp.binomial(sp.Rational(3, 2), j) * x ** (9 - 6 * j) * (p - x**6) ** j
            for j in range(5)
        )
    )
    q = sum(c for c in top.as_ordered_terms() if c.as_coeff_exponent(x)[1] >= 0)
    bracket = sp.Poly(2 * p * q.diff(x) - 3 * p.diff(x) * q, x)
    eq = [bracket.nth(4), bracket.nth(2), z * d - 1]
    assert bracket.degree() == 4 and not bracket.nth(1) and not bracket.nth(3)
    assert sp.groebner(eq + [a], z, d, b, a).contains(sp.Integer(1))
    G = sp.groebner(eq + [a - 1], z, d, b, a, domain=sp.QQ)
    assert G.contains(8 * b - 5) and G.contains(32 * d - 3)
    sol = {a: 1, b: sp.Rational(5, 8), d: sp.Rational(3, 32)}
    p, q = p.subs(sol), q.subs(sol)
    assert bracket.as_expr().subs(sol) == sp.Rational(189, 8192)
    assert sp.rem(q * q * p.diff(x), p, x).coeff(x, 5) == -sp.Rational(189, 131072)
    # Double root with the argument rescaled and outputs separately normalized.
    p = x * (1 + x**3)
    q = 1 + 4 * x**3 + 8 * x**6 / 3
    assert sp.expand(2 * p * q.diff(x) - 3 * p.diff(x) * q) == -3
    for j in (2, 3):
        assert (
            sp.rem(q**j * p.diff(x), p, x).coeff(x, 3)
            == 1 + 3 * sp.Rational(-1, 3) ** j
        )
    print("Scalar normalizations and moments checked.")


def singular(program):
    result = run(
        ["Singular", "-q"],
        input=program + "quit;\n",
        capture_output=True,
        text=True,
        check=True,
    )
    assert not result.stderr and "?" not in result.stdout, result
    return result.stdout.strip().splitlines()


def ss(f):
    return str(f).replace("**", "^")


def mate_data(k, l):
    """Translate two repeated roots to 0 and 1. Solve highest coefficients first."""
    t = sp.Symbol("t")
    na = 10 - 2 * k - 3 * l
    nd = k + 2 * l - 2
    roots = [0, 1] + list(sp.symbols("r2:" + str(k + l)))
    B = sp.prod(t - r for r in roots[l:])
    C = sp.prod(t - r for r in roots[:l])
    aa = sp.symbols("a0:" + str(na))
    dd = sp.symbols("d0:" + str(nd))
    A = t**na + sum(a * t**i for i, a in enumerate(aa))
    D = t**nd + sum(a * t**i for i, a in enumerate(dd))
    E = (
        A.diff(t) * B * C * D
        - 3 * A * sp.diff(B, t) * C * D
        - 7 * A * B * sp.diff(C, t) * D
        + 5 * A * B * C * D.diff(t)
    )
    E = sp.Poly(E, t)
    assert E.degree() == 6
    cs = [E.nth(i) for i in range(6, 0, -1)]
    solved = {}
    free = dd if na >= nd else aa
    for v in reversed(aa if na >= nd else dd):
        cond = sp.expand(cs.pop(0).subs(solved))
        f = cond.coeff(v)
        assert f and f.is_number and sp.degree(cond, v) == 1
        solved[v] = -(cond - f * v) / f
    eq = [sp.primitive(sp.expand(c.subs(solved)))[1] for c in cs]
    U = []
    for i, r in enumerate(roots):
        W = sp.prod(
            (r - o) ** (3 if j < l else 2) for j, o in enumerate(roots) if i != j
        )
        U.append(sp.expand(A.subs(solved).subs(t, r)) * W)
    const = sp.primitive(sp.expand(E.nth(0).subs(solved)))[1]
    return roots[2:] + list(free), eq, const, U


def mate_check(k, l, dimension):
    variables, equations, constant, U = mate_data(k, l)
    names = ",".join(map(str, variables)) + ",s"
    # Keep a rational Groebner basis. Check the leading terms survive the
    # reduction before testing invertibility in the finite free algebra.
    program = f"""ring r=0,({names}),dp;
option(redSB);
ideal I={",".join(map(ss, equations))},s*({ss(constant)})-1;
ideal G=std(I);
ideal J=G;
ideal L=lead(G);
print(vdim(G));print(size(G));
ring rp=1000003,({names}),dp;
ideal G=imap(r,J);
ideal H=imap(r,L);
int j; int nz=0;
for(j=1;j<=size(G);j++){{if(H[j]!=0 && H[j]==lead(G[j])){{nz++;}}}}
print(nz);
print(vdim(std(lead(G))));
G=std(G);
print(vdim(G));
ideal V={",".join(map(ss, U))};
V=reduce(V,G);
"""
    h = l or k
    e = 3 if l else 2
    xs = [sp.Symbol(f"x{i}") for i in range(1, h + 1)]
    for i, x in enumerate(xs, 1):
        others = "*".join(f"V[{j}]" for j in range(1, h + 1) if i != j)
        program += f"poly {x}=reduce(({others})^{e},G);\n"
    u, v = sp.symbols("u v")
    if h == 2:
        obstruction = sum(xs)
    elif h == 3:
        n = 7 if l else 3
        res = sp.resultant(u**n - xs[0], (-1 - u) ** n - xs[1], u)
        obstruction = sp.Poly(res, xs[0], xs[1]).homogenize(xs[2]).as_expr()
    else:

        def cubic(t, a, b):
            return (t - a - b) ** 3 - 27 * a * b * t

        x, y, z, w = xs
        # Determinant of multiplication by the second cubic modulo the first.
        first = cubic(v, x, y)
        second = -cubic(-v, z, w)
        entries = []
        for i in range(3):
            r = sp.rem(second * v**i, first, v)
            entries.extend([r.coeff(v, j) for j in range(3)])
        program += (
            "matrix M[3][3]="
            + ",".join("reduce(" + ss(p) + ",G)" for p in entries)
            + ";\n"
        )
        obstruction = "det(M)"
    program += f"""poly F=reduce({ss(obstruction)},G);
ideal T=std(G+ideal(F));
print(size(T));print(T[1]);
"""
    values = list(map(int, singular(program)))
    assert len(values) == 7 and values[1] == values[2]
    assert values[0] == values[3] == values[4] == dimension and values[-2:] == [1, 1]
    print((k, l), "dimension", dimension, "and unit obstruction checked.")


def mate_obstructions():
    assert sp.isprime(1000003)
    for k, l, dim in [(3, 0, 12), (4, 0, 72), (0, 2, 6), (1, 2, 42), (0, 3, 30)]:
        mate_check(k, l, dim)


def leading():
    a, b, c, d, T = sp.symbols("a b c d T")
    A = [1, a, b, c, d]
    B = [1]
    eq = []
    for k in range(1, 11):
        z = sp.expand(
            sum(
                (8 * i - 3 * k + 1) * A[i] * B[k - i]
                for i in range(max(1, k - 7), min(k, 4) + 1)
            )
        )
        if k <= 7:
            B.append(z / (3 * k - 1))
        else:
            eq.append(sp.primitive(z)[1])
    return (a, b, c, d, T), A, B, eq


def scalar_embedding():
    """Present the leading algebra, choose a residue of degree one at 191."""
    vs, A, B, eq = leading()
    a, b, c, d, T = vs
    program = f"""ring r=0,(a,b,c,d,T),dp;
option(redSB);
ideal I={",".join(map(ss, eq))},d*T-1;
ideal G0=std(I+ideal(a));
print(size(G0));print(G0[1]);
ideal G=std(I+ideal(a-1));
print(vdim(G));
ring S=0,(a,b,c,d,T),lp;
ideal H=fglm(r,G);
short=0;
print(size(H));
int i;for(i=1;i<=size(H);i++){{print(H[i]);}}
"""
    out = singular(program)
    assert out[:4] == ["1", "1", "9", "5"] and len(out) == 9
    sol = dict(zip(vs, [1, 15, 175, 124, 57]))
    assert sp.isprime(191)
    for z, line in zip([T, d, c, b, a], out[4:]):
        f = sp.sympify(line.replace("^", "**"), locals={str(x): x for x in vs})
        if z == T:
            g = sp.Poly(f, T, domain=sp.QQ)
            assert all(v.is_Integer for v in g.all_coeffs())
            assert g.degree() == 9 and g.is_irreducible and int(g.LC()) % 191
        else:
            assert all(v.is_Integer for v in sp.Poly(f, z, T).coeffs())
            assert f.free_symbols <= {z, T} and sp.degree(f, z) == 1
            assert f.coeff(z).is_Integer and int(f.coeff(z)) % 191
        assert f.subs(sol).is_Integer and int(f.subs(sol)) % 191 == 0
    z, h, linear = sp.symbols("z h linear")
    H = 1 + linear * z + h * z**2
    D = 1
    for i in range(1, 4):
        rhs = sp.expand(3 * z * H * sp.diff(D, z) + (z * H.diff(z) - 11 * H) * D)
        D += rhs.coeff(z, i) * z**i / (11 - 3 * i)
    rhs = sp.expand(3 * z * H * D.diff(z) + (z * H.diff(z) - 11 * H) * D)
    M = 35 * linear**4 - 126 * linear**2 * h + 54 * h**2
    assert sp.expand(rhs + 11 - z**4 * M / 10) == 0
    M = M.subs(linear, 1)
    assert sp.Poly(M, h).is_irreducible and M.subs(h, 8) % 191 == 0
    print("Irreducible leading degrees 9 and 2, common reduction at 191 checked.")
    return sol, A, B


def layers():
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
    R, *gs = ring("x0,x1,x2,x3,u,rho,h", K)
    weights = (1, 3, 4, 5, 1, 3, 1)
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

    # u and rho are the quadratic and linear coefficients in v(w).
    def force(key):
        m, j, k = key
        s = R.zero
        for d in range(1, min(3 * m - j, k) + 1):
            for r in range(min(d, (k - d) // 2) + 1):
                s -= (
                    vals.get((m, j + d, k - d - 2 * r), R.zero)
                    * comb(j + d, j)
                    * comb(d, r)
                    * gs[4] ** (d - r)
                    * gs[5] ** r
                )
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
        rhs = {}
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
    assert stats == [
        (11, 11, 1, 0),
        (10, 12, 0, 0),
        (11, 11, 1, 0),
        (11, 12, 1, 0),
        (11, 12, 1, 1),
        (10, 12, 0, 0),
        (10, 12, 0, 1),
        (8, 12, 0, 3),
        (8, 12, 0, 4),
        (6, 12, 0, 5),
        (6, 12, 0, 6),
        (4, 12, 0, 7),
    ]
    assert len(conditions) == 27
    program = f"""ring r=191,(x0,x1,x2,x3,u,rho,h),wp(1,3,4,5,1,3,1);
option(redSB);
ideal I={",".join(ss(r) for r in conditions)};
ideal G=std(I);
print(dim(G));print(vdim(G));print(size(G));
"""
    assert singular(program) == ["0", "2216", "329"]
    print("27 homogeneous constraints, only the origin over the algebraic closure.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    census()
    scalar_moments()
    mate_obstructions()
    layers()
