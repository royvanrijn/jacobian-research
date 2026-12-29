"""Finite rational controls for the universal product period in UP1."""

from fractions import Fraction as Q
from math import comb

from check_genus_eight_period import F, S, U, congruence, determinant, multiply, transpose


def matrix(n, entry):
    return [[entry(i, j) for j in range(n)] for i in range(n)]


def apply(mat, x):
    return [sum(a*b for a, b in zip(row, x)) for row in mat]


def endpoints(f):
    n = len(f)-1

    def value(x, y):
        return sum(c*x**(n-i)*y**i for i, c in enumerate(f))

    # Each homogeneous identity is tested on n+1 distinct slopes.
    for sign, g in [(1, U), (-1, congruence(S, U))]:
        q = [[2, sign], [sign, 2]]
        if congruence(g, q) != q:
            return False
        for b in range(n+1):
            p = (1, b)
            gp = apply(transpose(g), p)
            if value(*p) + value(*apply(transpose(S), p)):
                return False
            if value(*p) + value(*gp) + value(*apply(transpose(g), gp)):
                return False
    return True


def normal(g, s, k, b, wrong_dual=False):
    """Use actual complex fibre normals with the moving periods, v=(1,b)."""
    height = 100*g*g
    lower = (g, k) == (3, 2)
    if lower:
        pairs = [(0, 2), (1, 2)]
    else:
        pairs = [(0, 1)] + [(k, j) for j in range(2, g)]
    h = matrix(g, lambda i, j: int(i == j))
    if not lower:
        for i in range(2, g):
            h[i][1-k] = Q(i, 2*g+1)
    # A reduced chart on the branch. X need not be diagonal off the chosen row.
    x = matrix(g, lambda i, j: Q(0) if (k in (i, j) and i != j)
               else Q(i+j+1, 3*g))
    y = matrix(g, lambda i, j: 0 if (i < 2) != (j < 2)
               else int(i == j) if i < 2 else 4*(int(i == j)-Q(1, g+8)))
    if lower:
        y[0][1] = y[1][0] = Q(1, 3)
    y = congruence(h, y)
    betti = [[0 if j == k else Q(j+r+1, 2*(g+s)) for j in range(g)]
             for r in range(s)]

    def column(dx, dy, slot=None, dp=None, dq=None):
        # z = p + Zq. The second term in dz is dZ q, even for pure base fields.
        result = [z for i, j in pairs for z in (dx[i][j], height*dy[i][j])]
        for r, q in enumerate(betti):
            real = apply([dx[k]], q)[0]
            imag = apply([dy[k]], q)[0]
            if r == slot:
                real += dp[k] + apply([x[k]], dq)[0]
                imag += apply([y[k]], dq)[0]
            result.extend((real, height*imag))
        return result

    zero = matrix(g, lambda i, j: 0)
    empty = [0]*g
    v = [1, b] + [0]*(g-2)
    shear_row = [-b, 1] + [0]*(g-2)
    dual = v if wrong_dual else shear_row
    t = matrix(g, lambda i, j: int(i+j == 1))
    a = matrix(g, lambda i, j: v[i]*v[j])
    cols = [column(zero, congruence(h, t)), column(congruence(h, a), zero)]
    translations = [a]
    shears = []
    for j in range(2, g):
        shear = matrix(g, lambda r, c: shear_row[c] if r == j else 0)
        cross = matrix(g, lambda r, c: v[c]*(r == j) + v[r]*(c == j))
        shears.append(shear)
        translations.append(cross)
        # Differentiate h diag(I,4H^{-1}) h^t at the shear.
        base = matrix(g, lambda r, c: shear[r][c]+shear[c][r])
        if lower:
            product = multiply(shear, y)
            base = matrix(g, lambda r, c: product[r][c]+product[c][r])
        cols.extend((column(zero, congruence(h, base)),
                     column(congruence(h, cross), zero)))

    if any(apply(d, v) != empty or apply(transpose(d), dual) != empty
           or any(multiply(d, z) != zero for z in translations) for d in shears):
        raise ArithmeticError("noncommuting shear")
    if any(apply(z, dual) != empty for z in translations):
        raise ArithmeticError("noncommuting fibre field")
    for r in range(s):
        cols.extend((column(zero, zero, r, [-z for z in apply(x, dual)], dual),
                     column(zero, zero, r, apply(h, v), empty)))
    jac = height**(g-1)*(height*y[k][k])**s
    if lower:
        jac *= determinant([row[:2] for row in y[:2]])
    return determinant(transpose(cols)) / jac


def weights(f):
    m = (len(f)-1)//2
    powers = [[comb(2*m, i)*b**i for i in range(2*m+1)] for b in range(-m, m+1)]
    den = determinant(powers)
    return [determinant(powers[:i]+[f]+powers[i+1:])/den for i in range(len(f))]


def check():
    for m, f, target in [(5, (0, -4, 0, 25, 0, -42, 0, 25, 0, -4, 0), Q(1, 3)),
                         (7, F, Q(5, 13))]:
        bad = list(f)
        bad[m] += 1
        if not endpoints(f) or endpoints(bad):
            raise ArithmeticError("endpoint relations or negative control")
        w = weights(f)
        slopes = range(-m, m+1)
        for g in range(2, m+2):
            s = m+1-g
            for k in range(3 if g == 3 else 2):
                values = [normal(g, s, k, b) for b in slopes]
                factor = 0 if k == 2 else -1
                if values != [factor*b**m for b in slopes]:
                    raise ArithmeticError((g, s, k, values))
                if sum(t*z for t, z in zip(w, values)) != -factor*target/2:
                    raise ArithmeticError("period")
        print(f"g+s={m+1}, 2 <= g <= {m+1}. Binary periods {target/2} each, "
              f"lower branch zero in genus 3. Total {target}.")
    for b in range(-6, 7):
        if [normal(7, 0, k, b) for k in range(2)] != [-b**6, b**6]:
            raise ArithmeticError("odd genus control")
    try:
        normal(7, 1, 0, 2, wrong_dual=True)
    except ArithmeticError as error:
        if str(error) != "noncommuting fibre field":
            raise
    else:
        raise ArithmeticError("accepted wrong dual")
    print("Opposite signs for (7,0). Corrupted middle coefficients and wrong dual rejected.")


if __name__ == "__main__":
    check()
