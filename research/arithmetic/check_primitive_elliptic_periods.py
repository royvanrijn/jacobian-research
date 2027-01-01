"""Rational controls for the elliptic periods and genus-four and genus-five Chow formulas."""

from fractions import Fraction as Q
from math import comb, gcd

from check_even_genus_periods import coefficient, edges, manin, require
from check_genus_eight_period import congruence, determinant, multiply, transpose


def even_antisymmetric(row, scale):
    """Use t_{2i} - t_{N-2i} in increasing i, where t_j = x^(N-j)y^j."""
    degree = 4*(len(row)+1)
    f = [Q(0)]*(degree+1)
    for i, t in enumerate(row, 1):
        f[2*i] = scale*t
        f[degree-2*i] = -scale*t
    return tuple(f)


F9 = even_antisymmetric((8, -25, 26), Q(-15, 2))
F15 = even_antisymmetric((-22680000, 74614188, -98188000, 69215685,
                          -30321500, 8757005), Q(1, 120000))
G15 = even_antisymmetric((0, 312, -2000, 5565, -8500, 6745), Q(1, 23040000))


# Coefficients of x^(16-j)y^j in an odd Manin polynomial. The direct
# geodesic functional reads slot 1 divided by 16, normalized to one.
DIRECT9 = tuple(Q(2, 3)*(24, -154, 273, -143)[min(j, 16-j)//2] if j % 2 else Q(0)
                for j in range(17))


def period(f, d, primitive_matrices=False, *, marked=True):
    slot = 2 if marked else 1
    total = 0
    for a in range(1, d+1):
        if d % a:
            continue
        c = d//a
        for b in range(c):
            if primitive_matrices and gcd(a, b, c) > 1:
                continue
            # adj(M) has rows n^t and ell_p. Extract one factor
            # of ell_p directly, or two in the marked construction.
            for gamma in edges(b, c):
                total += coefficient(f, multiply(((c, -b), (0, a)), gamma), slot)
    return Q((-2 if marked else 1)*total, comb(len(f)-1, slot))


def series(limit):
    """E6 Delta, E6 Delta (E4^3 - 192 Delta), and E6 Delta^2."""
    def times(f, h):
        return [sum(f[i]*h[j-i] for i in range(j+1)) for j in range(limit+1)]

    def eisenstein(k, scale):
        return [1]+[scale*sum(t**(k-1) for t in range(1, j+1) if j % t == 0)
                    for j in range(1, limit+1)]

    e4 = eisenstein(4, 240)
    delta = [0, 1]+[0]*(limit-1)
    for n in range(1, limit):
        factor = [0]*(limit+1)
        for j in range(min(24, limit//n)+1):
            factor[n*j] = (-1)**j*comb(24, j)
        delta = times(delta, factor)
    f9 = times(eisenstein(6, -504), delta)
    g15 = times(f9, delta)
    f15 = [x-192*y for x, y in zip(times(f9, times(e4, times(e4, e4))), g15)]
    return f9, f15, g15


def mixed_normal(slope, *, marked=True):
    """Differentiate the branch on A_9 or the branch with two Betti rows on X_8."""
    h, height = (8 if marked else 9), 7
    r = h-2
    p, n, q = [2, 4], [2, 2], [2, -2]
    d = 12
    mat = [[p[0], -n[1]], [p[1], n[0]]]

    def dot(u, v):
        return sum(x*y for x, y in zip(u, v))

    def apply(m, v):
        return [dot(row, v) for row in m]

    def add(m, t):
        return [[a+b for a, b in zip(row, other)] for row, other in zip(m, t)]

    def zeros():
        return [[0]*h for _ in range(h)]

    def top(m):
        return [list(row)+[0]*r for row in m]+zeros()[2:]

    def lower(m):
        return zeros()[:2]+[[0, 0]+list(row) for row in m]

    # P^t n = (2,...,2), B^t n alternates between 2 and -2.
    P = [[Q(j+1, 13) for j in range(r)]]
    P.append([1-x for x in P[0]])
    B = [[Q(j+2, 17) for j in range(r)]]
    B.append([(-1)**j-x for j, x in enumerate(B[0])])
    a = [-2]*r
    b = [-2*(-1)**j for j in range(r)]
    # Choose X so q + Xn + P b = 3p/5.
    X = [[0, Q(1, 7)], [Q(1, 7), 0]]
    for i in range(2):
        X[i][i] = (Q(3, 5)*p[i]-q[i]-dot(P[i], b))/2-X[i][1-i]
    shear = [[int(i == j) for j in range(h)] for i in range(h)]
    translate = top(X)
    for i in range(2):
        shear[i][2:] = B[i]
        translate[i][2:] = P[i]
        for j in range(r):
            translate[j+2][i] = P[i][j]

    # Test the local determinant at a rational T. The absence of other
    # branches is not needed to differentiate this particular branch.
    R = [[Q(i+j+1, 11) for j in range(r)] for i in range(r)]
    V = [[int(i == j)+Q(1, 5) for j in range(r)] for i in range(r)]
    re = add(translate, congruence(shear, lower(R)))
    wall = congruence(mat, [[Q(height, d), 0], [0, Q(height, d)]])
    im = add(top(wall), congruence(shear, lower(V)))
    real, imag = q+a, n+b
    kernel = p+[0]*r
    require(dot(kernel, imag) == d and gcd(*kernel) == gcd(*real, *imag) == 2,
            "two imprimitive generators")
    require([x+y for x, y in zip(real, apply(re, imag))] == [Q(3, 5)*x for x in kernel]
            and apply(im, imag) == [height*x for x in kernel], "complex branch")

    def column(dx, dy):
        def project(m):
            z = apply(m, imag)
            return [p[0]*z[1]-p[1]*z[0]]+z[2:]
        return [t for pair in zip(project(dx), project(dy)) for t in pair]+([0, 0] if marked else [])

    def vertical(u, w):
        # E(lambda, -), E(mu, -) with E((u,w),(u',w'))=u.w'-w.u'.
        return [0]*(2*h-2)+[dot(kernel, w), dot(real, w)-dot(imag, u)]

    v = [1, slope]
    dq = congruence(mat, [[0, Q(height, d)], [Q(height, d), 0]])
    A = top([[x*y for x in v] for y in v])
    cols = [column(zeros(), top(dq)), column(A, zeros())]
    for j in range(2, h):
        cross, db = zeros(), zeros()
        for i in range(2):
            cross[i][j] = cross[j][i] = db[i][j] = v[i]

        def shear_derivative(t):
            m = multiply(multiply(db, lower(t)), transpose(shear))
            return add(m, transpose(m))

        cols += [column(congruence(shear, cross), zeros()),
                 column(shear_derivative(R), shear_derivative(V))]
    if not marked:
        return determinant(transpose(cols))/(height*d*determinant(V))
    # h_B^{-t} extends the upper covector by -B^t w, even at a zero.
    upper = [-slope, 1]
    w = upper + [-x for x in apply(transpose(B), upper)]
    point = apply(shear, v+[0]*r)
    require(apply(transpose(shear), w) == upper+[0]*r, "transported covector")
    require(dot(w, point) == 0, "theta contraction")
    cols += [vertical([-x for x in apply(translate, w)], w),
             vertical(point, [0]*h)]
    return determinant(transpose(cols))/(height*d*determinant(V))


def chow_controls():
    """Finite checks of the printed Chow formulas, not cycle comparisons."""
    # The cubic power-sum identity has degree <= 3 in each root.
    from itertools import combinations_with_replacement, product
    for roots in product(range(4), repeat=4):
        lhs = sum((x+y)**3 for x, y in combinations_with_replacement(roots, 2))
        rhs = 8*sum(x**3 for x in roots)+3*sum(roots)*sum(x*x for x in roots)
        require(lhs == rhs, ("symmetric square", roots))

    def sigma(n, k):
        return sum(b**k for b in range(1, n+1) if n % b == 0)

    # Reconstruct the coefficients from the Lagrangian counts, including
    # maps divisible by p, then compare with independent Fourier products.
    e4 = [1]+[240*sigma(d, 3) for d in range(1, 65)]
    e6 = [1]+[-504*sigma(d, 5) for d in range(1, 65)]
    for g, first, factor in [(4, 20, e4), (5, 11, e6)]:
        chow = [Q((-1)**g, 24), first]
        for d in range(2, 65):
            p = next(k for k in range(2, d+1) if d % k == 0)
            j = d//p
            r0 = chow[j//p] if j % p == 0 else 0
            r1 = (p+1)*(chow[j]-r0)
            low, high = p**(g-1), p**g
            lagrangians = (1+low)*(1+high)
            r2 = lagrangians*(chow[j]-r0)-(1+low)*r1
            require(lagrangians-low-high == 1+p**(2*g-1), ("Hodge eigenvalue", g, p))
            chow.append(r0+r1+r2)
        for d, value in enumerate(chow):
            coeff = sum(e4[i]*factor[d-i] for i in range(d+1))
            require(24*value == (-1)**g*coeff, ("Eisenstein product", g, d))
            if d:
                require(value == first*sigma(d, 2*g-1), ("divisor sum", g, d))
    print("Cubic power sums on 256 tuples and genus 4 and 5 Hecke counts against E4^2 and E4 E6 through 64 passed.")


def main():
    chow_controls()
    rows = []
    for f, target in zip((F9, F15, G15), series(8)):
        require(manin(f), "Manin relations")
        bad = list(f)
        bad[2] += 1
        require(not manin(bad), "corrupted tensor")
        values = [period(f, d) for d in range(1, 9)]
        require(values == target[1:], (values, target[1:]))
        rows.append(values[:2])
    require(rows == [[1, -528], [1, 0], [0, 1]], rows)
    require(period(F9, 4)-period(F9, 4, primitive_matrices=True) == 2**16,
            "omitted scalar matrix")
    for t in range(-8, 9):
        require(mixed_normal(t) == -(2*t-4)**2*(2+2*t)**14, ("normal", t))
    require(manin(DIRECT9), "direct Manin relations")
    require([period(DIRECT9, d, marked=False) for d in range(1, 9)] == series(8)[0][1:],
            "direct periods versus Delta E6")
    require(period(DIRECT9, 4, marked=False)
            - period(DIRECT9, 4, primitive_matrices=True, marked=False) == 2**16,
            "direct scalar contribution")
    for t in range(-8, 9):
        require(mixed_normal(t, marked=False) == -(2*t-4)*(2+2*t)**15,
                ("direct normal", t))
    print("Direct genus-nine periods through degree 8, scalar and 17 normal checks passed.")
    print("Manin and Fourier checks through degree 8 passed.")
    print("Periods in degrees 1, 2:", rows)
    print("Mixed degree-12 normals on X_8 at 17 slopes and negative controls passed.")


if __name__ == "__main__":
    main()
