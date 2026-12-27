#!/usr/bin/env python3
"""Check all 38 contact rows and the coefficient tests on the large group."""

from fractions import Fraction
from math import comb, factorial

from flint import fmpq_poly, nmod_mat

from verify_axial_seventeen import EVEN, QUINTIC, multiply, partitions, reduce_poly
from verify_axial_twenty_two import ONE, P, X, series


def norm(f):
    return f*pow(int(f[0]), -1, P)


COUNTS = {0: (0, 17), 1: (1, 11), 2: (2, 5), 3: (3, 16), 5: (5, 4), 7: (7, 9),
          8: (8, 3), 10: (10, 8), 11: (11, 2), 13: (13, 7), 14: (14, 1),
          16: (16, 6), 17: (17, 0), 19: (19, 5), 22: (2, 22), 28: (1, 28), 34: (0, 34)}

ROWS = [
    (0, 0, 0, 5, 5, 14), (0, 0, 0, 5, 8, 11), (0, 0, 0, 8, 8, 8),
    (0, 0, 1, 1, 5, 17), (0, 0, 1, 1, 8, 14), (0, 0, 1, 1, 11, 11),
    (0, 0, 1, 2, 5, 5, 11), (0, 0, 1, 2, 5, 8, 8), (0, 0, 1, 5, 5, 5, 8),
    (0, 0, 1, 5, 5, 13), (0, 0, 1, 5, 7, 11), (0, 0, 1, 5, 8, 10),
    (0, 0, 1, 7, 8, 8), (0, 0, 3, 5, 5, 11), (0, 0, 3, 5, 8, 8),
    (0, 1, 1, 1, 2, 5, 14), (0, 1, 1, 1, 2, 8, 11), (0, 1, 1, 1, 5, 5, 11),
    (0, 1, 1, 1, 5, 8, 8), (0, 1, 1, 1, 5, 16), (0, 1, 1, 1, 7, 14),
    (0, 1, 1, 1, 8, 13), (0, 1, 1, 1, 10, 11), (0, 1, 1, 3, 5, 14),
    (0, 1, 1, 3, 8, 11), (0, 1, 22, 5, 5, 11), (0, 1, 22, 5, 8, 8),
    (0, 28, 5, 5, 5, 8), (34, 1, 5, 5, 5, 8), (1, 1, 1, 1, 1, 2, 17),
    (1, 1, 1, 1, 1, 5, 14), (1, 1, 1, 1, 1, 8, 11), (1, 1, 1, 1, 1, 19),
    (1, 1, 1, 1, 3, 17), (1, 1, 1, 22, 5, 14), (1, 1, 1, 22, 8, 11),
    (1, 1, 28, 5, 5, 11), (1, 1, 28, 5, 8, 8),
]


def list_tests():
    cases = [(r, b) for r, b in partitions(12) if b >= 85]
    assert len(cases) == 38
    assert [r for r, _ in cases] == [tuple(COUNTS[i] for i in row) for row in ROWS]
    assert all(b == 85 for _, b in cases)
    special = {1, 4, 5, 10, 12, 16, 20, 21, 22, 23, 24, 30, 31, 33, 34, 35}
    for i, (row, _) in enumerate(cases, 1):
        if i in special:
            continue
        target = (11, 2) if (11, 2) in row else (8, 3)
        rest = list(row)
        rest.remove(target)
        a, u = target
        j = 1 if a == 11 else 2
        gain = Fraction(6*(a-1)-5*j, 5*(a+u-1))
        degree = j
        for b, v in rest:
            if b+v > 17:
                degree += b
                continue
            power = j+1 if (b, v) == target else 0
            degree += power
            assert not b or Fraction(6*(b-1)-5*power, 5*(b+v-1)) < gain
        assert degree <= 10 and gain > 0


def large_poles():
    # Two double zeros of the degree-five numerator in row 10.
    u, v = 4*(1+X)*7, -3*X*7
    a = [0*X, ONE]
    for j in range(2, 6):
        a.append(a[-1]*u+a[-2]*v)
    r = a[5]-(1+X)*a[4]+X*a[3]
    assert r == -(X+2)*(X+5)*(X+7)*(X+9)
    assert u**2+4*v == 2*(X+2)*(X+9)
    for h in (10, 12):
        p = X**3*(X-1)*(X-h)
        q = X**2-X*int(u(h))-int(v(h))
        g, rem = divmod(p-p % q, q**2)
        assert not rem and (p % q).degree() == 0
        assert ((X-1)**9*(X-h)**9*g**12).inverse_series_trunc(3)[2] == 16

    for r, m, value in [(4, 22, 5), (3, 20, 4)]:
        p = X**r*(X-1)**(5-r)
        g = p//(X-r*7)**2
        assert p-p(r*7) == g*(X-r*7)**2
        e = (1-X)**(17-2*r)*g**12
        assert e.inverse_series_trunc(m)[m-18] == value
    p = X**4*(X-1)
    g = p//(X-11)**2
    r = 2*(15*(X-1)+9*X)*g.derivative()+12*X*(X-1)*g.derivative().derivative()
    assert g.gcd(r).degree() == 0
    assert (12*sum(range(1, 5))*pow(5, -1, P)) % P != 0


def double_pairs(k):
    # For p=X^k(X-1)^(6-k) and q=X^2+aX+b, the cubic and
    # quadratic remainders are m*b+n and 3*b^2+d*b+e.
    t = 6-k
    m, n = 6*X+2*t, -4*X**3-3*t*X**2-2*(t-1)*X
    d, e = -2*t*X-2*(t-1), -3*X**4-2*t*X**3-(t-1)*X**2
    resultant = 3*n**2-d*n*m+e*m**2
    assert m.gcd(n).degree() == 0
    assert sum(mult for _, mult in resultant.roots()) == resultant.degree()
    p = X**k*(X-1)**t
    values = {}
    for a, _ in resultant.roots():
        a = int(a)
        b = -int(n(a))*pow(int(m(a)), -1, P) % P
        q = X**2+a*X+b
        assert (p % q**2).degree() <= 1
        if not b or q(1) == 0 or (a*a-4*b) % P == 0:
            continue
        values[a] = (b, norm(p//q**2))
    return values


def fourteen():
    # Three double zeros, row 1. Match degrees five to three of the square.
    u = -(1+X)*9
    v = (X-u**2)*9
    w = -u*v
    r = v**2+2*u*w
    assert norm(r) == norm((X-6)*(X-3)*(X-1)**2)
    for a, value in [(6, 14), (3, 5)]:
        g = norm((X-1)*(X-a))
        assert series(14, 14, g**5, g**9, g**2, 7)[6][10] == value
    pairs = double_pairs(4)
    assert {a: b for a, (b, _) in pairs.items()} == {1: 8, 15: 10}
    for a, value in [(1, 13), (15, 7)]:
        g = pairs[a][1]
        assert series(14, 14, (1-X)**8*g, (1-X)**11*g**12, (1-X)**5, 7)[6][10] == value
    p = X**4*(X-1)
    g = norm(p//(X-11)**2)
    assert series(14, 14, (1-X)**7*g, (1-X)**16*g**12, (1-X)**2, 7)[6][10] == 15
    a = norm(X-11)
    assert series(14, 14, (1-X)**5*g*a**2, (1-X)**9*g**12*a**24,
                  (1-X)**2*a**2, 7)[6][10] == 3

    # Rows 16 and 31. Calculate the first two coefficients after the constant.
    for b1, b2 in [(g[1]-5-2*X, g[2]-5*g[1]+10-2*(g[1]-5)*X+X**2),
                   (-5*ONE, 10*ONE)]:
        c1 = 14*pow(13, -1, P)*(-12*b1)
        c2 = 14*pow(12, -1, P)*(-12*b2+78*b1**2)
        u1 = 8*b1+10*c1
        u2 = 8*b2+28*b1**2+10*c2+45*c1**2+80*b1*c1
        assert (u1-2).gcd(u2-2*u1+1).degree() == 0


def scalar_units():
    # Reconstruct the one additional scalar coefficient m'(10)/17.
    t, one = fmpq_poly([0, 1]), fmpq_poly([1])
    g = fmpq_poly(list(QUINTIC))
    e = [t, *(fmpq_poly(list(row))/d for d, row in EVEN), one, one]
    f = [None]*10+[one]
    for j in reversed(range(10)):
        f[j] = (sum((1+2*(j+7)-5*k)*e[k]*f[j+7-k]
                    for k in range(7) if j+7-k <= 10) % g)/(20-2*j)
    v = multiply([one*0]+multiply(f, f, g), [j*e[j] for j in range(1, 8)], g)
    while len(v) > 7:
        h = v.pop()
        for i in range(7):
            v[len(v)-7+i] = (v[len(v)-7+i]-h*e[i]) % g
    assert reduce_poly(2*v[-1]/17, P).derivative()(10) == 13
    assert -8*pow(7, -1, P) % P == 11
    assert (11-9-101*11) % P == 13
    assert (13*pow(4, -1, P)-21*13*pow(5, -1, P)) % P == 9
    for d in range(2, 17):
        k = 16//d
        assert k+16-k*d <= 8


def exponential(w):
    g = 0*X
    for f in w[1:]:
        g = g.gcd(sum(int(f[16-k])*pow(factorial(k), -1, P)*X**k for k in range(16)))
    assert g.degree() == 0


def seventeen():
    pairs = double_pairs(5)
    assert {a: b for a, (b, _) in pairs.items()} == {3: 11, 4: 13, 8: 4}
    for a, value in [(3, 2), (4, 3), (8, 15)]:
        g = pairs[a][1]
        b, d = (1-X)**5*g, (1-X)**9*g**12
        assert d.inverse_series_trunc(17)[16] == value
        assert pow(value, 4, P) != 1
        w = series(17, 16, b, d, (1-X)**4, 8)
        for start in range(2):
            assert nmod_mat([[int(f[n]) for n in range(start, 16, 2)] for f in w], P).rank() == 8
        exponential(w[:7])

    # The zero residue condition at the extra balanced child in row 30.
    g = (X**5-1)**5
    h = sum(X**(j-6)*int(g[j])*comb(j, 6) for j in range(6, 26))
    assert h == 11*X**4*(X**5-14**5)*(X**5-7**5)**2
    for a, value in [(14, 16), (7, 8)]:
        r = norm(X-a)
        b, d = (1-X**5)*r**2, (1-X**5)**12*r**7
        assert d.inverse_series_trunc(17)[16] == value
        exponential(series(17, 16, b, d, r, 10))


def last():
    coeffs = [(-1)**(5-j)*comb(5, j)*pow(5*j-23, -1, P) % P for j in range(6)]
    assert sum(coeffs) % P == 12 and 12*13 % P
    assert Fraction(4, 23) > Fraction(1, 17)
    assert [(a, u) for a in range(20) for u in range(6)
            if 0 < a+u < 24 and (2*u-5*a) % P == 0] == [
                (2, 5), (5, 4), (8, 3), (11, 2), (14, 1), (17, 0)]
    assert series(14, 14, (1-X)**5, (1-X)**9, (1-X)**2, 8)[7][10] == 11
    w = series(17, 16, (1-X)**2, (1-X)**7, ONE, 11)
    # Recover the constant-row entry at n=16, not retained by series().
    # For this entry the inverse series through degree 16 suffices.
    z = ONE
    d = (1-X)**7
    for i in range(1, 16):
        j = 16-i
        z -= int((z**j*d.inverse_series_trunc(16))[i])*pow(j, -1, P)*X**i
    theta, f = X*z, X
    for i in range(2, 17):
        f -= int(theta(f)[i])*X**i
    v = pow(((1-f)**2).inverse_series_trunc(17)*f.derivative(), 8, X**17)
    w[0] = v
    assert all(g[16] == 1 for g in w)
    for b in range(2, 17):
        for r in range(b):
            cols = range(r, 17, b)
            assert nmod_mat([[int(f[n]) for n in cols] for f in w], P).rank() == len(cols)
    p, q = X**2-1, X**5-11*X**3+4*X
    assert 2*p*q.derivative()-5*p.derivative()*q == -15*pow(4, -1, P) % P
    assert pow(12, 5, P) == 3 and {12*(a+b) % P for a in (1, 10) for b in (1, 10)} == {7, 13, 2}


if __name__ == "__main__":
    list_tests()
    large_poles()
    fourteen()
    scalar_units()
    seventeen()
    last()
    print("All 38 partitions, pole tests, scalar coefficients and moment columns verified.")
