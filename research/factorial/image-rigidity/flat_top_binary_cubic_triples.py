"""Exact modular certificates for binary cubic triples. See FLAT_TOP_LINEAR_FORMS.md."""

from collections import Counter
from math import comb, isqrt, prod
from multiprocessing import Pool

from flint import nmod_mat, nmod_mpoly_ctx, nmod_poly


def prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n) + 1))


def row(j, p):
    """H_j modulo p, with powers of X at zero removed, p > j."""
    c = [1]
    for k in range(1, j + 1):
        a = c[-1] * (j - k + 1) * (2*j + k - 1) * pow(k, -1, p) % p
        if not a:
            break
        c.append(a)
    return nmod_poly(c[::-1], p)


def project(f, g, p):
    r = f.resultant(g, 1)
    return nmod_poly([int(r[j, 0]) for j in range(r.degrees()[0] + 1)], p)


def lift(pol, ctx):
    return ctx.from_dict({(j, 0): int(c) for j, c in enumerate(pol)})


def direct(n, p):
    """Unshortened divided differences. Disjoint projections suffice."""
    if not (prime(p) and p > 3*(n+2)):
        return False
    ctx = nmod_mpoly_ctx.get(("x", "y"), p)
    x, y = ctx.gens()
    rows = [lift(row(n+i, p), ctx) for i in range(3)]
    a, b, c = [(f - f.compose(y, x)) // (x - y) for f in rows]
    return project(a, b, p).gcd(project(a, c, p)).is_one()


def separates(value, r):
    # Powers spanning the quotient imply injectivity on geometric roots.
    n = r.degree()
    h = nmod_poly([1], r.modulus())
    matrix = []
    for _ in range(n):
        matrix.append(h.coeffs() + [0]*(n - h.length()))
        h = (h * value) % r
    return nmod_mat(matrix, r.modulus()).rank() == n


def shortened(n, ell):
    # 2*n+ell is p or 2*p. The three valuations change at d,d+3,d+6.
    p = 2*n + ell if ell % 2 else n + ell//2
    d = n - ell
    if not (5 <= ell < n and prime(p) and p > n+2 and p > 3):
        return False
    z = nmod_poly([0, 1], p)
    a, b, c = rows = [row(n+i, p).left_shift(3*i) for i in range(3)]
    if not a.gcd(b).gcd(c).is_one():
        return False
    u, v, w = [d*f + z*f.derivative() for f in rows]
    if not u.gcd(v).gcd(w).is_one():
        return False

    ctx = nmod_mpoly_ctx.get(("x", "y"), p)
    x, y = ctx.gens()
    A, B, C = [lift(f, ctx) for f in rows]

    def cross(f):
        return (A*f.compose(y, x) - f*A.compose(y, x)) // (x - y)

    projection = project(cross(B), cross(C), p)
    if not projection:
        return False
    projection = projection.right_shift(next(i for i, t in enumerate(projection) if t))
    r = nmod_poly([1], p)
    for factor, _ in projection.factor_squarefree()[1]:
        r *= factor
    if r.degree() <= 1:
        return True
    power = z.pow_mod(d, r)
    return any(separates((power * (a + k*b + k*k*c)) % r, r) for k in range(1, 5))


def certify(m):
    n = m + 1
    if m <= 25:
        if any(direct(n, p) for p in (1009, 10007, 100003)):
            return 0
    else:
        for ell in range(5, min(61, n)):
            if shortened(n, ell):
                return ell
    raise ArithmeticError(f"unresolved start {m}")


def controls():
    p = 101
    z = nmod_poly([0, 1], p)
    for n, ell in [(8, 7), (15, 8), (17, 7)]:
        q = 2*n + ell if ell % 2 else n + ell//2
        assert prime(q)
        for i in range(3):
            j = n+i
            literal = nmod_poly([(comb(j, k)*prod(range(2*j, 2*j+k))) % q
                                 for k in reversed(range(j+1))], q)
            assert literal == row(j, q).left_shift(n-ell+3*i)
    assert row(2, p) == z*z + 8*z + 20
    assert separates(z, z*z - 1)
    assert not separates(z*z, z*z - 1)
    assert not shortened(20, 5) and not shortened(4, 5)
    assert direct(2, p) and shortened(99, 13)
    for n in range(10, 16):
        assert direct(n, 1009)
        assert any(shortened(n, ell) for ell in range(5, n))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to include controls")
    controls()
    with Pool(4) as pool:
        counts = Counter(pool.imap(certify, range(1, 10001), chunksize=10))
    print("Binary cubic triples excluded at starts 1..10000")
    print("Counts by ell (0 for direct checks)", sorted(counts.items()))
