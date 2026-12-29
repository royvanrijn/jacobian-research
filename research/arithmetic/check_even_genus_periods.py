"""Exact controls for E1 and the genus 10 and 14 matrices. CPython 3.12."""

from fractions import Fraction as Q
from math import comb, gcd

from check_genus_eight_period import F, S, U, congruence, determinant, multiply, transpose


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def symmetric_odd(row, scale):
    middle = 2*len(row) - 1
    f = [Q(0)] * (2*middle + 1)
    for i, a in enumerate(row):
        f[2*i+1] = f[-2*i-2] = scale*a
    return tuple(f)


F10 = symmetric_odd((108, -715, 1452, -1560, 1430), -17)
F14 = symmetric_odd((-5565492, 36525125, -71341998, 64135500,
                     -28433405, 0, 9360540), Q(-5, 9))
G14 = symmetric_odd((-91548, 601711, -1182522, 1091442,
                     -552805, 133722, 0), Q(-5, 792))


def coefficient(f, mat, j):
    """Coefficient of x^(N-j)y^j after the left column action."""
    (a, b), (c, d) = mat
    n = len(f)-1
    return sum(value * comb(n-i, j-t)*a**(n-i-j+t)*c**(j-t)
               * comb(i, t)*b**(i-t)*d**t
               for i, value in enumerate(f) if value
               for t in range(max(0, j-n+i), min(j, i)+1))


def manin(f):
    u2 = multiply(U, U)
    return all(coefficient(f, S, j) == -x and
               x + coefficient(f, U, j) + coefficient(f, u2, j) == 0
               for j, x in enumerate(f))


def edges(b, c):
    """Split b/c -> infinity into directed gamma(0 -> infinity)."""
    h = gcd(b, c)
    b, c = b//h, c//h
    while c:
        t = (-pow(b, -1, c)) % c if c > 1 else 0
        s = (1 + b*t)//c
        require(s*c-b*t == 1 and 0 <= t < c, "Farey step")
        yield ((s, b), (t, c))
        b, c = s, t


def period(f, d, primitive_only=False):
    m = (len(f)-1)//2
    total = 0
    for a in range(1, d+1):
        if d % a:
            continue
        c = d//a
        for b in range(c):
            if primitive_only and gcd(a, b, c) > 1:
                continue
            # The rows of adj(M) are n^t and ell_p. Extract the middle
            # coefficient after applying adj(M) to the edge tensor.
            for gamma in edges(b, c):
                total += coefficient(f, multiply(((c, -b), (0, a)), gamma), m)
    return Q(-2*total, comb(2*m, m))


def series(limit):
    """Direct products for E4 and Delta, truncated modulo q^(limit+1)."""
    def times(f, h):
        return [sum(f[i]*h[j-i] for i in range(j+1)) for j in range(limit+1)]

    e4 = [1]+[240*sum(t**3 for t in range(1, j+1) if j % t == 0)
              for j in range(1, limit+1)]
    delta = [0, 1]+[0]*(limit-1)
    for n in range(1, limit):
        factor = [0]*(limit+1)
        for j in range(min(24, limit//n)+1):
            factor[n*j] = (-1)**j*comb(24, j)
        delta = times(delta, factor)
    f8 = times(delta, e4)
    f10 = times(f8, e4)
    g14 = times(f8, delta)
    f14 = [a+20000*b for a, b in zip(times(f10, times(e4, e4)), g14)]
    return ([Q(5*t, 13) for t in f8], f10, f14, g14)


def mixed_normal(g, slope):
    """Differentiate (3) and (5) at z=M i, with both generators imprimitive."""
    r, height = g-2, 7
    p, n = (2, 4), (2, 2)
    d = sum(x*y for x, y in zip(n, p))
    mat = [[p[0], -n[1]], [p[1], n[0]]]
    # w = Bp is the constant column 2. P/2 begins in 1.
    h = [[int(i == j) for j in range(g)] for i in range(g)]
    for j in range(2, g):
        b = Q(j, 2*g+1)
        h[j][:2] = [1-2*b, b]
    zero = [[0]*g for _ in range(g)]

    def top(block):
        return [list(row)+[0]*r for row in block] + zero[2:]

    def image(a):
        return [row[0]*n[0]+row[1]*n[1] for row in a]

    def project(x):
        t = Q(n[0]*x[0]+n[1]*x[1], d)
        return [p[0]*x[1]-p[1]*x[0]]+[y-2*t for y in x[2:]]

    def column(dx, dy):
        re = project(image(dx))
        im = project(image(dy))
        return [a for x, y in zip(re, im) for a in (x, height*y)]

    units = [[int(i == j) for j in range(g)] for i in range(1, g)]
    require(abs(determinant([project(u) for u in units])) == 2, "covolume")
    eye = [[1, 0], [0, 1]]
    q = top(congruence(mat, [[Q(t, d) for t in row] for row in eye]))
    dq = top(congruence(mat, [[0, Q(1, d)], [Q(1, d), 0]]))
    # Lower diagonal block is constant and drops out of every derivative.
    require(image(congruence(h, q)) == list(p)+[2]*r, "wall")
    v = [1, slope]
    a = top([[x*y for x in v] for y in v])
    cols = [column(zero, congruence(h, dq)), column(congruence(h, a), zero)]
    for j in range(2, g):
        db, cross = [row[:] for row in zero], [row[:] for row in zero]
        db[j][:2] = [-slope, 1]
        for i in range(2):
            cross[i][j] = cross[j][i] = v[i]
        t = multiply(multiply(db, q), transpose(h))
        dy = [[t[i][k]+t[k][i] for k in range(g)] for i in range(g)]
        cols += [column(zero, dy), column(congruence(h, cross), zero)]
    return determinant(transpose(cols)) / (height**(g-1)*d)


def main():
    limit = 8
    rows = []
    for f, target in zip((F, F10, F14, G14), series(limit)):
        require(manin(f), "Manin relations")
        bad = list(f)
        bad[len(f)//2] += 1
        require(not manin(bad), "corrupted tensor")
        values = [period(f, d) for d in range(1, limit+1)]
        require(values == target[1:], (values, target[1:]))
        rows.append(values[:2])
    require(rows == [[Q(5, 13), Q(1080, 13)], [1, 456],
                     [1, 20936], [0, 1]], rows)
    require(determinant(rows[2:]) == 1, "genus 14 determinant")
    require(period(F10, 4)-period(F10, 4, primitive_only=True) == 2**18,
            "omitted scalar matrix")
    for g in (10, 14):
        m = g-1
        for b in range(-m, m+1):
            require(mixed_normal(g, b) == -((2*b-4)*(2+2*b))**m,
                    ("normal", g, b))
    print("Manin and Fourier checks through degree 8 passed.")
    print("Periods in degrees 1, 2:", rows, "determinant 1 in genus 14.")
    print("Mixed degree-12 normals and negative controls passed.")


if __name__ == "__main__":
    main()
