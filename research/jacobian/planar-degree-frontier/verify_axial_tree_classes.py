#!/usr/bin/env python3
"""Check all 7 sextic and 30 octic axial classes at the split prime 4021."""

from flint import fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx

P = 4021
BASE = fmpz_mod_poly_ctx(P)
X = BASE.gen()
ROOTS = [a for a in range(P) if pow(a, 5, P) == 1]

# Coefficients in ascending powers of b^2. The first list defines the
# parameter. The others supply a_4, a_5/b, a_6, a_7/b, a_8, respectively.
OCTIC = (
    [302, 2825, 994, 1166, 3641, 1941, 3312, 968, 393, 2089,
     3550, 2756, 3505, 1853, 3701, 1308, 3599, 677, 3922, 2084,
     775, 2963, 3267, 1939, 1190, 965, 627, 1998, 118, 1577,
     1],
    [595, 2629, 2956, 2390, 1622, 1245, 3536, 2130, 3007, 339,
     2507, 1086, 1674, 2042, 2560, 2526, 1486, 1590, 176, 3122,
     163, 200, 1545, 125, 1350, 2121, 2868, 3636, 273, 520],
    [3080, 894, 915, 2020, 1816, 3884, 2977, 2151, 375, 3592,
     2043, 2795, 2473, 3575, 235, 3245, 1080, 3337, 3947, 1869,
     2650, 650, 845, 1238, 3116, 1066, 1300, 2713, 1933, 2207],
    [2905, 1094, 3359, 2526, 879, 1317, 3468, 1555, 1828, 2723,
     331, 357, 632, 476, 1366, 2917, 554, 2520, 3847, 1955,
     2333, 328, 731, 664, 757, 1868, 3876, 776, 1842, 3421],
    [2631, 696, 1774, 3100, 2947, 1651, 287, 2538, 3241, 2794,
     3020, 3469, 780, 1768, 2421, 825, 829, 2918, 340, 2549,
     2207, 2336, 2126, 2940, 300, 1161, 640, 507, 2281, 3790],
    [1429, 1482, 733, 1043, 1076, 3137, 596, 2533, 968, 931,
     3866, 330, 2480, 3816, 890, 197, 3289, 1617, 3786, 333,
     2182, 1492, 1488, 57, 3160, 118, 3051, 772, 432, 566],
)


def series(field, a, numerator, bound):
    """Expand (sum a[j] t^j)^(numerator/2) by logarithmic differentiation."""
    h = [field(1)]
    for k in range(1, bound + 1):
        v = sum(((numerator+2)*j - 2*k) * a[j]*h[k-j]
                for j in range(1, min(k+1, len(a))))
        h.append(v/field(2*k))
    return h


def lift(field, a, star=False):
    r = len(a)-1
    m, n = 5*r//2, 7*r//2-1
    h = series(field, a, 5, n)
    assert all(v == 0 for v in h[m+1:n]) and h[n] != 0
    if star:
        assert r == 6 and a == [field(x) for x in (1, 0, 0, 0, 0, 1, 0)]
        return
    assert a[:3] == [field(1), field(0), field(1)]
    u = series(field, a, 3, n)
    mat = [[u[i-j] for j in range(3, r+1)] for i in range(m+1, n)]
    assert len(mat) == r-2
    for i in range(r-2):
        j = next(j for j in range(i, r-2) if mat[j][i] != 0)
        mat[i], mat[j] = mat[j], mat[i]
        for j in range(i+1, r-2):
            c = mat[j][i]/mat[i][i]
            mat[j] = [x-c*y for x, y in zip(mat[j], mat[i])]


def test(field, a, degree, sizes, star=False):
    lift(field, a, star)
    R = fq_default_poly_ctx(field)
    A = R(a[::-1])
    y = R.gen()
    q = P**degree
    assert degree % field.degree() == 0 and pow(y, q, A) == y
    h = pow(A.derivative(), (q-1)//5, A)
    groups = [(h-t).gcd(A) for t in ROOTS]
    assert [g.degree() for g in groups] == sizes and sum(sizes) == A.degree()
    if any(0 < 2*x < A.degree() for x in sizes):
        return
    assert sorted(sizes) == [0, 0, 0, 4, 4]
    for B in groups:
        if B.degree():
            value = pow(A.derivative()*pow(A//B, 5, B), 17, B)
            assert pow(value, P-1, B).degree() > 0


def sextics():
    K = fq_default_ctx(P, 1)
    test(K, [K(x) for x in (1, 0, 0, 0, 0, 1, 0)], 1, [1, 0, 0, 0, 5], True)
    test(K, [K(x) for x in (1, 0, 1, 0, 1806, 0, 2402)], 2, [0, 0, 0, 2, 4])
    g = X**2 + 1705*X + 1859
    assert g.is_irreducible()
    K = fq_default_ctx(modulus=g)
    z = K.gen()
    c = 3340*z + 1279
    assert c**P != c
    test(K, [K(1), K(0), K(1), K(0), c, K(0), 2168*z+199], 4, [0, 4, 0, 0, 2])
    g = X**3 + 65*X**2 + 734*X + 3164
    assert g.is_irreducible()
    K = fq_default_ctx(modulus=g)
    b = K.gen()
    assert (b**2)**P != b**2
    a = [K(1), K(0), K(1), b, 3120*b**2+3672*b+2514,
         1999*b**2+3404*b+688, 1088*b**2+1815*b+2337]
    test(K, a, 9, [3, 2, 0, 1, 0])


def octics():
    f = BASE(OCTIC[0])(X**2)
    assert f.degree() == 60 and f[0] and f.gcd(f.derivative()).degree() == 0
    factors = sorted((g for g, k in f.factor()[1]), key=lambda g: g.degree())
    assert [g.degree() for g in factors] == [4, 8, 48]
    assert factors[0]*factors[1]*factors[2] == f
    for g, sizes in zip(factors, ([0, 6, 0, 2, 0], [0, 4, 0, 4, 0], [0, 0, 4, 0, 4])):
        assert g.is_irreducible()
        K = fq_default_ctx(modulus=g)
        b = K.gen()
        a = [K(1), K(0), K(1), b]
        for row in OCTIC[1:]:
            v = K(0)
            for x in reversed(row):
                v = v*b**2+x
            a.append(v*b**(len(a) % 2))
        test(K, a, 2*g.degree(), sizes)


if __name__ == "__main__":
    assert len(ROOTS) == 5
    sextics()
    octics()
    print("All 7 sextic and 30 octic axial classes excluded at 4021.")
