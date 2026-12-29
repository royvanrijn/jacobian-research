"""Finite audit of BC1 from polynomial minors of (2) over Q[x], Z=t+x.

No triangular entries or pivots from (4) or (5) are used as input.
Run with CPython 3.12 and python-flint 0.9.0.
"""
from fractions import Fraction
from math import ceil, factorial, inf

from flint import fmpq_mat, fmpq_poly as Poly


def check(ok, *data):
    if not ok:
        raise AssertionError(data)


def v(q):
    def order(n):
        return (n & -n).bit_length() - 1
    return order(abs(int(q.numerator))) - order(int(q.denominator)) if q else inf


def gauss(poly, s):
    return min((v(c) + i*s for i, c in enumerate(poly.coeffs()) if c), default=inf)


def at_zero(num, den, power=0):
    """Value of x^power * num / den at 0, rejecting any uncancelled pole."""
    d = next(i for i, c in enumerate(den.coeffs()) if c)
    if not num:
        return 0
    n = next(i for i, c in enumerate(num.coeffs()) if c)
    check(n + power >= d, "unexpected pole", n, d, power)
    return num[n] / den[d] if n + power == d else 0


def entry(t, e, i, j):
    r = 2*i - j
    if r < 0:
        return Poly(0)
    # Consecutive binomials of i+j-Z-1 in (2).
    choose, prev = Poly(1), Poly(0)
    for k in range(1, r+1):
        choose, prev = choose * Poly([i+j-t-k, -1]) / k, choose
    return 4**(i+j) // 2 * (2*choose + (1+3*e)*prev)


def minors(t, e, n, H, transpose):
    """Fraction-free elimination, with one-based indices.

    After k steps the trailing rectangle consists of minors bordering
    the leading k-square. Above it are determinants with one column
    replaced, giving Cramer's rule for that same leading square.
    """
    A = {(i, j): entry(t, e, j, i) if transpose else entry(t, e, i, j)
         for i in range(1, n+1) for j in range(1, H+1)}
    D, borders, replacements = [Poly(1)], {}, {}
    for k in range(1, n+1):
        D.append(A[k, k])
        check(D[k], "zero determinant", k)
        for i in range(k, n+1):
            for j in range(k, n+1):
                borders[k, i, j] = A[i, j]
        for i in range(1, n+1):
            if i == k:
                continue
            for j in range(k+1, H+1):
                val, rem = divmod(D[k]*A[i, j] - A[i, k]*A[k, j], D[k-1])
                check(not rem, "inexact division", k, i, j)
                A[i, j] = val
        for i in range(1, k+1):
            for h in range(k+1, H+1):
                replacements[k, i, h] = A[i, h]
    return D, borders, replacements


def groups(height):
    # Take the longest minimum-slope chord starting at each vertex.
    a = 0
    while a+1 < len(height):
        slope, end = min((Fraction(height[b]-height[a], b-a), -b)
                         for b in range(a+1, len(height)))
        yield a+1, -end, slope
        a = -end


def E(i, j, e):
    r = j-i
    return (r + sum(v(q) for q in range(i-r+e, i+2*r+e))
            - v(factorial(r)) - v(factorial(r-1)))


def boundaries(t, e, s, y, blocks):
    """Check (14b) when the largest possible interval has merged."""
    a = (t-e)//3 + 1
    b = t-a
    p = ceil(s)-1
    if a >= b or p < 1:
        return
    if any(q % 2**(p+1) == 0 for q in range(3*a+e-t, 3*b+e-t)):
        return
    for i, (u, w, mu) in enumerate(blocks):
        if (u, w) != (a, b):
            continue
        r = b-a
        check(y[a]-y[a-1]-mu <= p+1-2*r, "merged difference", t, e, s)
        for j, h in ((i-1, a-1), (i+1, b)):
            if not 0 <= j < len(blocks):
                continue
            l, _, nu = blocks[j]
            gap = y[h+1]-2*y[h]+y[h-1]
            check(gap >= p+2-r and y[l]-y[l-1]-nu <= r and abs(nu-mu) >= 1,
                  "boundary gap", t, e, s, h)
        return True
    return False


def audit(t, e, n, H, depths, transpose):
    D, F, G = minors(t, e, n, H, transpose)
    d, sign = (t-e)//3, (-1)**(e+1)*2**(2*t-1+e)
    # For I=[a,b], B_I has denominator D[a-1]. The last |I| rows
    # of the Cramer solution with denominator D[b] give P^N transposed.
    # N is R^T on the original input and L on the transposed input.
    def P(b, i, h, power=0):
        return at_zero(G[b, i, h], D[b], power)

    for i in range(1, t//2+1):
        j = t-i
        if d < i and j <= n:
            for u in range(i, j+1):
                for w in range(i, j+1):
                    check(at_zero(F[i, u, w], D[i-1]) == sign*(u+w == t),
                          "reversal", t, e, i, u, w)
        if i >= j:
            continue
        rho = P(i, i, j, 1)
        check(v(rho) == E(i, j, e), "residue", t, e, i)
        for h in range(i+1, H+1):
            expected = 0 if h < j or not rho else rho if h == j else rho*P(j, j, h)
            check(P(i, i, h, 1) == expected, "propagation", t, e, i, h)

    for depth in depths:
        s = Fraction(depth)
        y = [gauss(delta, s) for delta in D]
        blocks = list(groups(y))
        for a, b, mu in blocks:
            eta = min(s, v(t-a-b))-E(a, b, e) if a < b else 0
            check(y[a]-y[a-1]-mu == eta == mu-y[b]+y[b-1] and eta >= 0,
                  "endpoints", t, e, s, a, b)
            for i in range(a, b+1):
                for j in range(a, b+1):
                    check(gauss(F[a, i, j], s) >= y[a-1]+mu, "block", t, e, s, i, j)
                for h in range(b+1, H+1):
                    check(gauss(G[b, i, h], s) > y[b], "outside", t, e, s, i, h)
        merged = boundaries(t, e, s, y, blocks)
        if (t, e, s) in {(5, 0, 5), (17, 0, 12), (29, 0, 19), (29, 1, 20)}:
            check(merged, "missing full interval", t, e, s)
        if (t, e, s) == (5, 0, 5):
            check((2, 3, 9) in blocks and y[2]-y[1] == 12, "weight 148")
        if (t, e) == (29, 0):
            joined = [(a, b, mu) for a, b, mu in blocks if 10 <= a <= 19]
            expected = ([(10, 11, 38+s), (12, 17, 57), (18, 19, 76-s)]
                        if s < 19 else [(10, 19, 57)])
            check(joined == expected, "merger", s, joined)

    if (t, e) == (29, 0):
        left, right = (10, 11), (18, 19)
        V = fmpq_mat([[at_zero(F[10, i, j], D[9], -1) for j in left] for i in left])
        W = fmpq_mat([[P(11, i, h, 1) for i in left] for h in right])
        # G reads a column replacement, so its residue acts on the
        # transpose of the eliminated block in the same orientation.
        target = fmpq_mat([[0, sign], [sign, 0]])
        check(W*V.transpose() == target, "reflected inverse")
        check(W*V != target, "undetected orientation error")
        check(v(P(10, 10, 19, 1)) == 18 and min(map(v, W.entries())) == 19,
              "individual versus grouped residue")
        check(all(v(P(11, i, h, 1)) > 19 for i in left for h in range(20, H+1)),
              "later residues")


if __name__ == "__main__":
    for t, e, n, H, depths in [
        (3, 1, 3, 8, [1, 2, 4]),
        (5, 0, 4, 10, [1, 2, 5]),
        (6, 0, 5, 12, [2, 5]),
        (6, 1, 5, 12, [2, 5, 8]),
        (17, 0, 13, 26, [10, 12]),
        (29, 0, 21, 42, [18, "37/2", 19, 20]),
        (29, 1, 21, 42, [18, "37/2", 19, 20]),
    ]:
        for transpose in (False, True):
            audit(t, e, n, H, depths, transpose)
        print(f"t={t}, e={e}, {n} by {H}, both orientations passed")
