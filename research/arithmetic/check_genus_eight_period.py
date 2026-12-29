"""Exact checks for N8.1. No input files or third-party packages."""

from fractions import Fraction as Q
from math import comb

# x^(14-i) y^i in the order i = 0,...,14.
F = (0, 36, 0, -245, 0, 539, 0, -660, 0, 539, 0, -245, 0, 36, 0)
S = ((0, -1), (1, 0))
U = ((1, -1), (1, 0))


def transpose(m):
    return list(zip(*m))


def multiply(m, n):
    return [[sum(a*b for a, b in zip(row, col)) for col in transpose(n)] for row in m]


def congruence(h, t):
    return multiply(multiply(h, t), transpose(h))


def act(g, f):
    (a, b), (c, d) = g
    answer = [0] * 15
    for i, coeff in enumerate(f):
        for j in range(15-i):
            for k in range(i+1):
                answer[j+k] += (
                    coeff * comb(14-i, j) * a**(14-i-j) * c**j
                    * comb(i, k) * b**(i-k) * d**k
                )
    return answer


def endpoints(f):
    if act(S, f) != [-z for z in f]:
        raise ArithmeticError("wrong S parity")
    for sign, g in [(1, U), (-1, congruence(S, U))]:
        q = [[2, sign], [sign, 2]]
        gf = act(g, f)
        if congruence(g, q) != q or any(map(sum, zip(f, gf, act(g, gf)))):
            raise ArithmeticError("endpoint orbit")


def determinant(matrix):
    m = [list(map(Q, row)) for row in matrix]
    det = Q(1)
    for i in range(len(m)):
        if not m[i][i]:
            pivot = next((j for j in range(i+1, len(m)) if m[j][i]), None)
            if pivot is None:
                return Q(0)
            m[pivot], m[i] = m[i], m[pivot]
            det = -det
        det *= m[i][i]
        for j in range(i+1, len(m)):
            r = m[j][i] / m[i][i]
            if r:
                m[j] = [x-r*y for x, y in zip(m[j], m[i])]
    return det


def normal(a, b, k):
    """Columns dt, A, B1, C1, ... at t=0, ordered rows Re, Im for each entry."""
    h = [[int(i == j) for j in range(8)] for i in range(8)]
    for j in range(2, 8):
        h[j][1-k] = Q(j, 17)
    normals = [(0, 1)] + [(k, j) for j in range(2, 8)]

    def column(real, imag):
        return [v for i, j in normals for v in (real[i][j], 100*imag[i][j])]

    zero = [[0]*8 for _ in range(8)]
    dt = [row[:] for row in zero]
    dt[0][1] = dt[1][0] = 1
    v = [a, b] + [0]*6
    cols = [column(zero, congruence(h, dt)),
            column(congruence(h, [[x*y for x in v] for y in v]), zero)]
    for j in range(2, 8):
        shear = [row[:] for row in zero]
        cross = [row[:] for row in zero]
        for i, w in enumerate((-b, a)):
            shear[i][j] = shear[j][i] = w
            cross[i][j] = cross[j][i] = v[i]
        cols.extend((column(zero, congruence(h, shear)),
                     column(congruence(h, cross), zero)))
    return determinant(transpose(cols)) / 100**7


def period():
    # Resolve F as a sum of (x+b*y)^14 by Cramer's rule.
    slopes = range(-7, 8)
    powers = [[comb(14, i) * b**i for i in range(15)] for b in slopes]
    den = determinant(powers)
    weights = [determinant(powers[:i] + [F] + powers[i+1:]) / den for i in range(15)]
    if [sum(w*x for w, x in zip(weights, col)) for col in transpose(powers)] != list(F):
        raise ArithmeticError("pure power reconstruction")
    result = []
    for k in (0, 1):
        values = [normal(1, b, k) for b in slopes]
        if values != [-b**7 for b in slopes]:
            raise ArithmeticError("normal determinant")
        result.append(sum(w*z for w, z in zip(weights, values)))
    if result != [Q(5, 26)] * 2:
        raise ArithmeticError(result)
    return result


if __name__ == "__main__":
    endpoints(F)
    bad = list(F)
    bad[7] += 1
    try:
        endpoints(bad)
    except ArithmeticError:
        pass
    else:
        raise ArithmeticError("accepted corrupted middle coefficient")
    left, right = period()
    print(f"Endpoint relations OK. Branches {left} and {right}. Period {left+right}.")
