"""Exact controls for the period orders. CPython 3.12, standard library."""

from fractions import Fraction as Q
from math import comb

from check_even_genus_periods import (
    coefficient, edges, manin, multiply, period, require, symmetric_odd,
)


def v2(x):
    if not x:
        raise ValueError("valuation of zero")
    a, b = x.numerator, x.denominator
    return (a & -a).bit_length() - (b & -b).bit_length()


def fourier(limit):
    """Integer q-products with coefficient at limit included."""
    def product(a, b):
        return [sum(a[i] * b[j-i] for i in range(j+1)) for j in range(limit+1)]

    delta = [0, 1] + [0]*(limit-1)
    for i in range(1, limit):
        terms = [(i*j, (-1)**j * comb(24, j)) for j in range(min(limit//i, 24)+1)]
        delta = [sum(c * delta[r-s] for s, c in terms if s <= r) for r in range(limit+1)]
    e4 = [1] + [240 * sum(j**3 for j in range(1, i+1) if i % j == 0)
                for i in range(1, limit+1)]
    return product, delta, e4


def twist(f, p):
    """Signed sum over a/p to infinity with rows (p,-a), (0,1)."""
    m = (len(f)-1)//2
    squares = {i*i % p for i in range(1, p)}
    total = sum((1 if a in squares else -1)
                * coefficient(f, multiply(((p, -a), (0, 1)), g), m)
                for a in range(1, p) for g in edges(a, p))
    return Q(-2*total, comb(2*m, m))


def degree_test(r, s, lam):
    """Formula (10) for a^2 = r*a+s, using a local root to sufficient precision."""
    disc = r*r + 4*s
    precision = v2(2*lam-r) + disc.bit_length()
    modulus = 1 << precision
    require((lam*lam-r*lam-s) % modulus == 0, "root precision")

    def psd(x, y):
        # C(x,y) has diagonal x, s*x+r*y and off-diagonal y.
        z = s*x + r*y
        return x >= 0 and z >= 0 and x*z >= y*y

    # 0 <= C <= G implies 0 <= x <= 2 and y^2 <= 2*G_22.
    cap = 2*(2*s+r*r)
    require(cap < (modulus//2)**2, "one possible y per x")
    feasible = []
    for x in range(3):
        y = ((r-lam)*x + modulus//2) % modulus - modulus//2
        if psd(x, y) and psd(2-x, r-y):
            feasible.append((x, y))
    return precision, feasible


def weight24():
    f = symmetric_odd((Q(462, 1615), -Q(71, 38), Q(609, 170), -3, 1, 0), 1)
    g = symmetric_odd((Q(6660, 29393), -Q(363, 247), Q(605, 221), -Q(363, 182), 0, 1), 1)
    require(manin(f) and manin(g), "weight 24 Manin tensors")
    a, b = period(f, 1), period(f, 2)
    c, e = period(g, 1), period(g, 2)
    det = a*e-b*c
    require(det != 0, "geometric basis")

    def coordinates(u, v):
        return (u*e-v*b)/det, (a*v-c*u)/det

    product, delta, e4 = fourier(10)
    h = product(delta, product(product(e4, e4), e4))
    t = product(delta, delta)
    for n in range(1, 6):
        geom = coordinates(period(f, n), period(g, n))
        require(geom == (h[n]-t[n]*h[2], t[n]), ("degree", n))
    # T_2^2 = T_4 + 2^23 in the basis 1, T_2.
    s, r = h[4]-t[4]*h[2]+2**23, t[4]
    require((s, r) == (20468736, 1080), "quadratic relation")
    require(min(v2(t[i]) for i in (3, 5)) == 4, "odd index")
    B = {p: coordinates(twist(f, p), twist(g, p)) for p in (5, 13, 29)}
    u, v = B[5]
    norm = u*(u+r*v) - s*v*v
    slopes = []
    for p in (13, 29):
        x, y = B[p]
        scale = Q(5, p)**12 / norm
        const = scale * (x*(u+r*v)-s*y*v)
        linear = scale * (u*y-x*v)
        require(v2(const) == 0, "unit constant")
        slopes.append(v2(linear))
        print(f"R_{p} = {const} + ({linear}) T_2")
    require(min(slopes) == 5, "squared index")
    # Recover the simple root of X^2 - (r/8)X - s/64 reducing to 1.
    D = r*r + 4*s
    precision = (D-1).bit_length()
    root = 1
    for bit in range(1, precision+3):
        if (root*root-(r//8)*root-s//64) % (2 << bit):
            root += 1 << bit
    modulus = 1 << precision
    lam = 8*root % modulus
    require((lam*lam-r*lam-s) % modulus == 0 and v2(lam) == 3, "slope three")
    require(degree_test(r, s, 8*root) == (30, [(0, 0)]), "degree two")
    require(degree_test(8, 0, 8) == (10, [(0, 0), (1, 0)]), "split degree one")
    # For norm < 2 we have |x| < 2 and |2y-rx| < 2 sqrt(D).
    require(4*D < (20000-abs(r))**2, "box")
    def short(l):
        return [(x, y) for x in (-1, 0, 1) for y in range(-10000, 10001)
                if (x or y) and (2*y-r*x)**2 < (4-x*x)*D
                and ((l-r)*x+y) % modulus == 0]
    require(not short(lam), "short dual vector")
    require((1, 0) in short(r), "corrupted local line")
    print(f"Weight 24: v2 indices 4,5 (in full order), lambda = {lam} mod 2^{precision}.")


def determinant(a):
    """Fraction-free elimination, with row pivoting."""
    a = [row[:] for row in a]
    last, sign = 1, 1
    for i in range(len(a)-1):
        p = next((p for p in range(i, len(a)) if a[p][i]), None)
        if p is None:
            return 0
        if p != i:
            a[i], a[p] = a[p], a[i]
            sign = -sign
        for j in range(i+1, len(a)):
            for k in range(i+1, len(a)):
                a[j][k], rem = divmod(a[i][i]*a[j][k]-a[j][i]*a[i][k], last)
                require(not rem, "inexact elimination")
        last = a[i][i]
    return sign*a[-1][-1]


def odd_controls():
    # Cover the small cases and three successive changes of binary scale.
    limit = 130
    product, delta, e4 = fourier(2*(limit//3)-1)
    one = [1] + [0]*(len(e4)-1)
    dp, ep = [one], [one]
    for _ in range(limit//3):
        dp.append(product(dp[-1], delta))
    for _ in range(limit):
        ep.append(product(ep[-1], e4))
    # Bit i represents the coefficient of s^i in F_2[s].
    W = [0, 1]
    for _ in range(limit):
        W.append((W[-1] << 1) ^ W[-2] ^ (W[-2] << 2))
    hits = []
    for K in range(3, limit+1):
        d = K//3
        odd = [product(dp[j], ep[K-3*j])[1:2*d:2] for j in range(1, d+1)]
        value = determinant(odd)
        bound = 2*d*(d-1)
        require(value % (1 << bound) == 0, ("index bound", K))
        bit = (value >> bound) & 1
        V = [W[j] ^ W[j+1] for j in range(K-d, K)]
        matrix = [[(v >> i) & 1 for i in range(d)] for v in V]
        require(bit == determinant(matrix) % 2, ("binary determinant", K))
        sharp = K == 3 or any(0 <= K - 2**m <= 2 for m in range(2, 8))
        require(bit == sharp, ("sharp cases", K))
        if bit:
            hits.append(4*K)
        if K == 7:
            require(v2(value) == 6 and not sharp, "strict example")
    print(f"First odd minors for 3 <= K <= {limit}. Sharp weights {hits}.")


if __name__ == "__main__":
    weight24()
    odd_controls()
