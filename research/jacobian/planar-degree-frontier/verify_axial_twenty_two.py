#!/usr/bin/env python3
"""Check the contact patterns and local coefficients for twenty-two roots."""

from fractions import Fraction

from flint import nmod_poly

from verify_axial_seventeen import partitions


P = 17
X = nmod_poly([0, 1], P)
ONE = 1+0*X


def contact():
    # Earlier proper groups are accounted for by the preceding contact test.
    top = [g for g, bound in partitions(11) if bound >= 76]
    assert sorted(top) == sorted([
        ((0, 17), (0, 17), (1, 11), (5, 4), (5, 4), (11, 2)),
        ((0, 17), (0, 17), (1, 11), (5, 4), (8, 3), (8, 3)),
        ((0, 17), (1, 11), (1, 11), (1, 11), (5, 4), (14, 1)),
        ((0, 17), (1, 11), (1, 11), (1, 11), (8, 3), (11, 2)),
        ((1, 11), (1, 11), (1, 11), (1, 11), (1, 11), (17, 0)),
    ])


def infinity():
    # Entries for b_i^17 in rows 72..76, before the factor -1/2.
    b = 1-X**5
    table = []
    for j in range(72, 77):
        row = []
        for i in range(1, 5):
            n = j-17*i
            if n > 55:
                row.append(None)
            elif n % 5 == 0:
                row.append((0, int((b**11)[n])))
            else:
                r = n % 5
                row.append((r, int((11*b**10)[n-r])))
        table.append(row)
    assert table == [
        [(0, 16), (3, 6), (1, 15), (4, 11)],
        [None, (4, 6), (2, 15), (0, 6)],
        [None, (0, 12), (3, 15), (1, 9)],
        [None, (1, 2), (4, 15), (2, 9)],
        [None, (2, 2), (0, 14), (3, 9)],
    ]
    c = Fraction(1)
    for j in range(15):
        c = -c*(Fraction(5, 2)-j)/(j+1)
    assert c.numerator*pow(c.denominator, -1, P**2) % P**2 == 238
    a = Fraction(1, P)
    b = (1+a)/P
    d = (1+b)/P
    nu = 1/(1+d)
    assert a < b < d < 2*a and nu == Fraction(4913, 5220)
    assert nu.denominator == 4*9*5*29
    assert all((nu*n/16).denominator % 29 == 0 for n in range(1, 17))


def series(a, h, exterior, denominator, test, length):
    """Solve the reduced residue equations and revert theta directly."""
    z = ONE
    for i in range(1, h):
        j = h-i
        v = (z**j*denominator.inverse_series_trunc(h))[i]
        z -= int(v)*pow(j, -1, P)*X**i
        assert (z**j*denominator.inverse_series_trunc(h))[i] == 0
    theta = X*z
    f = X
    for i in range(2, h+1):
        f -= int(theta(f)[i])*X**i
    assert theta(f).truncate(h+1) == X
    # Use W_j directly, avoiding the coefficient extraction by residues.
    # Work to degree h-1, enough also for j>0 in the last column n=h.
    e = 6*pow(5, -1, P) % P
    q = (exterior(f)*(f//X)**a).truncate(h)
    w = (test(f)*pow(q.inverse_series_trunc(h)*f.derivative(), e, X**h)).truncate(h)
    return [(f**j*w).truncate(h+j) for j in range(length)]


def fourteen():
    p = X**4*(X-1)
    g = X**3+4*X**2+X+14
    assert p-p(11) == (X-11)**2*g
    assert g.gcd(g.derivative()).degree() == 0 and g(11)*g(0)*g(1) != 0
    u = g*pow(14, -1, P)
    w = series(14, 14, (1-X)**5*u, (1-X)**9*u**12*(1-X*pow(11, -1, P))**17,
               (1-X)**2, 8)
    assert [int(f[10]) for f in w] == [14, 5, 16, 6, 8, 7, 9, 3]


def seventeen():
    b = 1-X**5
    assert int((b**12).inverse_series_trunc(17)[16]) == 0
    w = series(17, 16, b, b**12, ONE, 10)
    assert all(f[j] == 1 for j, f in enumerate(w))
    # No coefficient of degree 16 in W_0 is needed.
    for n, j, expected in [(10, 5, 4), (11, 6, 2), (12, 2, 4), (13, 8, 15),
                           (14, 9, 13), (15, 5, 16), (16, 6, 11)]:
        assert int(w[j][n]) == expected


if __name__ == "__main__":
    contact()
    infinity()
    fourteen()
    seventeen()
    print("Five top partitions, five high coefficients, valuation and moment columns verified.")
