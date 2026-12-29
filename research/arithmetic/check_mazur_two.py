"""Finite identities for the dyadic conductor obstruction. CPython 3.12.3."""

from collections import Counter
from fractions import Fraction
from math import comb, inf


def require(ok, *data):
    if not ok:
        raise ArithmeticError(*data)


def v(n):
    return (n & -n).bit_length() - 1 if n else inf


def packets():
    """KR3 (13), with j running through a whole period, then (14)."""
    raw = set()
    for k in range(0, 128, 2):
        K, e = divmod(k // 2, 2)
        for j in range(4):
            a = 1 + pow(3, k-1, 512) + 128*(2*e-1)*j*(K-j)
            raw.add((k, a % 512, (1 + pow(5, k-1, 512)) % 512))
    twisted = {((k+2*i) % 128, a*pow(3, i, 512) % 512, b*pow(5, i, 512) % 512)
               for k, a, b in raw for i in range(128)}
    counts = Counter((min(9, v(a-1-pow(3, k-1, 512))),
                      min(9, v(b-1-pow(5, k-1, 512)))) for k, a, b in twisted)
    require(len(raw) == 128 and counts == {
        (4, 5): 1536, (5, 6): 768, (6, 7): 384, (7, 8): 128, (7, 9): 64,
        (8, 8): 32, (8, 9): 64, (9, 8): 32, (9, 9): 64}, counts)
    print(len(raw), "KR3 signatures,", len(twisted), "twisted triples")


def column(t, e, ell, K, j):
    """Unscaled B^(K+t) A^e F^(j+t/2), t=1 at level 8, t=2 at level 2."""
    n = ell*(2*K+t)//2 + 1

    def mul(f, g):
        return [sum(f[i]*g[h-i] for i in range(h+1)) for h in range(n)]

    def inv(f):
        require(f[0] == 1, "constant term")
        g = [1]
        for h in range(1, n):
            g.append(-sum(f[i]*g[-i] for i in range(1, h+1)))
        return g

    def eisenstein(r, c):
        return [1] + [c*sum(d**r for d in range(1, h+1) if h % d == 0)
                      for h in range(1, n)]

    half = [1] + [0]*(n-1)
    for i in range(1, n):
        half = mul(half, [comb(12, h//i) if h % i == 0 else 0 for h in range(n)])
    F = [0] + mul(half, half)[:-1]
    B = mul(eisenstein(3, 240), inv([1] + [256*x for x in F[1:]]))
    A = mul(eisenstein(5, -504), inv(mul(B, [1] + [-512*x for x in F[1:]])))
    f = half if t == 1 else mul(half, half)
    if e:
        f = mul(f, A)
    for _ in range(K+t):
        f = mul(f, B)
    basis = [f]
    for _ in range(K):
        basis.append(mul(basis[-1], F))
    k = 4*(K+t) + 2*e
    z = ell**(k-1)

    def coeff(h):
        return basis[j][(h-t)//2] if h >= t else 0

    y = [coeff(ell*h) + (z*coeff(h//ell) if h % ell == 0 else 0)
         - (1+z)*coeff(h) for h in range(t, 2*K+t+1, 2)]
    out = []
    for i, f in enumerate(basis):
        require(f[i] == 1, "leading term")
        out.append(y[i])
        y = [a-out[-1]*b for a, b in zip(y, f)]
    return out


def small_levels():
    for t in (1, 2):
        for e in (0, 1):
            for ell in (3, 5):
                modulus = 128 if t == 2 else (64 if ell == 3 else 256)
                target = 0 if t == 2 else modulus//2
                diag = [column(t, e, ell, i+j, j)[j] % modulus
                        for i in (0, 1) for j in (0, 1)]
                require(diag == [target]*4, "diagonal", t, e, ell, diag)
                if modulus > 64:
                    upper = [column(t, e, ell, j, j)[j-1] % (modulus//64)
                             for j in range(1, 5)]
                    require(upper == [0]*4, "upper", t, e, ell, upper)
    print("Levels 2 and 8: 32 diagonal and 24 upper entries")


def mul2(g, h):
    a, b, c, d = g
    x, y, z, w = h
    return a*x+b*z, a*y+b*w, c*x+d*z, c*y+d*w


def paths(ell):
    terms = [(1, (1, 0, 0, ell)), (1, (ell, 0, 0, 1))]
    for u in range(2, ell, 2):
        for s in (-1, 1):
            g = (ell, -s*u, 0, 1)
            terms.append((1, g))
            for _ in range(u//2):
                g = mul2(g, (1, 0, 2*s, 1))
                terms.append((-1, g))
                t = 1 if (ell, u) == (5, 2) else -1
                g = mul2(g, (1, 2*s*t, 0, 1))
                terms.append((1, g))
            require(g[1] == 0, "endpoint", g)
    return terms


def choose(z, i):
    out = Fraction(1)
    for j in range(i):
        out *= (z-j)/(j+1)
    return out


def expansion(ell, terms):
    """Coefficients of y^i x^j after dropping D(a) and the right B_ell."""
    require(all(a*d-b*c == ell and b % 2 == c % 2 == 0
                for _, (a, b, c, d) in terms), "path matrix")
    table = {}
    for i in range(5):
        for j in range(5-i):
            z = sum(s*choose(Fraction(c, 2*a), i)*choose(Fraction(b, 2*a*ell), j)
                    for s, (a, b, c, _) in terms)
            require(z.denominator % 2, "integral expansion")
            table[i, j] = v(z.numerator)
    wanted = {
        3: [[2, inf, 3, 3, 1], [inf, 1, 0, 0], [inf, 0, 0], [inf, 0], [inf]],
        5: [[1, inf, 5, 5, 3], [inf, 2, 1, 3], [inf, 1, 0], [inf, 3], [inf]],
    }
    require(table == {(i, j): z for i, row in enumerate(wanted[ell])
                      for j, z in enumerate(row)}, "path coefficients", ell, table)


def main():
    packets()
    small_levels()
    for ell in (3, 5):
        terms = paths(ell)
        expansion(ell, terms)
        try:
            expansion(ell, terms[:-1])
        except ArithmeticError as exc:
            require(exc.args[0] == "path coefficients", "wrong rejection")
        else:
            raise ArithmeticError("missing edge accepted")
        print(f"T{ell}: {len(terms)} signed terms, degree four checked, missing edge rejected")


if __name__ == "__main__":
    main()
