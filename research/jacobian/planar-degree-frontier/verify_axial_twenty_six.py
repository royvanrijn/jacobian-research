#!/usr/bin/env python3
"""Check all top partitions at 26 and the auxiliary calculations at 17."""

from fractions import Fraction as Q
from math import comb

from flint import nmod_mat

from verify_axial_seventeen import partitions
from verify_axial_twenty_two import ONE, P, X, series


def unbalanced():
    a, b, c, d, e, f, g = (0, 17), (1, 11), (5, 4), (8, 3), (11, 2), (14, 1), (17, 0)
    rows = [(a, a, a, c, c, c, e), (a, a, a, c, c, d, d),
            (a, a, b, b, c, c, f), (a, a, b, b, c, d, e),
            (a, a, b, b, d, d, d), (a, b, b, b, b, c, g),
            (a, b, b, b, b, d, f), (a, b, b, b, b, e, e)]
    assert sorted(rows) == sorted(t for t, n in partitions(13) if n >= 90)


def fourteen():
    p = X**4*(X-1)**2
    g = X**4+5*X**3+11*X**2+3*X+1
    assert p-p(12) == (X-12)**2*g
    b = (1-X)**8*g
    w = series(14, 14, b, (1-X)**11*g**12, (1-X)**5, 7)
    assert w[6][10] == 6

    # Modulo Y^2-uY-v, a_i is the coefficient of Y in Y^i.
    u, v = 5*(1+X)*3, -4*X*3
    a = [0*X, ONE]
    for i in range(2, 7):
        a.append(a[-1]*u+a[-2]*v)
    k = a[6]-(1+X)*a[5]+X*a[4]
    assert k == 3*(X+1)*(X-2)*(X-9)*(X**2+7*X+1)
    assert u**2+4*v == 4*(X**2+7*X+1)
    for h, want in [(16, 6), (2, 3), (9, 14)]:
        p = X**4*(X-1)*(X-h)
        q = X**2-X*int(u(h))-int(v(h))
        assert (p % q).degree() == 0
        g, r = divmod(p-p % q, q**2)
        assert not r and g(0)
        g *= pow(int(g[0]), -1, P)
        b = (1-X)*(1-X*pow(h, -1, P))
        w = series(14, 14, b**5*g, b**9*g**12, b**2, 7)
        assert w[6][10] == want


def seventeen():
    p = X**5*(X-1)
    g = (p-p(15))//(X-15)**2
    assert p-p(15) == g*(X-15)**2
    g *= pow(int(g[0]), -1, P)
    b = (1-X)**5*g
    d = (1-X)**9*g**12
    assert d.inverse_series_trunc(17)[16] == 9
    assert pow(9, -1, P) == 2 and pow(2, 4, P) == P-1
    w = series(17, 16, b, d, (1-X)**4, 8)
    # Only the rows with j>0 are needed for column sixteen.
    odd = nmod_mat([[int(f[n]) for n in range(1, 17, 2)] for f in w], P)
    even = nmod_mat([[int(f[n]) for n in range(0, 16, 2)] for f in w], P)
    assert odd.rank() == even.rank() == 8
    coeffs = [11, 7, 12, 4, 3, 9, 3, 1]
    assert all(sum(c*int(f[2*i]) for i, c in enumerate(coeffs, 1)) % P == 0
               for f in w[1:])


def parts(n, start=1):
    if n == 0:
        yield ()
    for i in range(start, n+1):
        for rest in parts(n-i, i):
            yield (i, *rest)


def balanced():
    bound = [0]
    for k in range(1, 13):
        b = max((n for _, n in partitions(k)), default=0)
        split = [c for c in parts(k) if len(c) > 1]
        q = max([7*k-1, b]+[sum(bound[i] for i in c) for c in split])
        bound.append(q)
        if k in (7, 9, 11):
            assert all(sum(bound[i]//17*17 for i in c) < q for c in split)
    assert bound == [0, 6, 13, 20, 27, 34, 41, 51, 57, 68, 74, 85, 91]
    count = 0
    tests = {7: (2, Q(16, 25)), 9: (6, Q(2, 5)), 11: (9, Q(1, 5))}
    for c in parts(13):
        if len(c) < 2:
            continue
        p = [bound[i]//17*17 for i in c]
        assert sum(p) < 90
        if 5 in c or sum(max(7*i-1, j) for i, j in zip(c, p)) < 90:
            continue
        count += 1
        k = c[-1]
        assert k in (7, 9, 11, 12) and p[-1] > 7*k-1
        if k == 12:
            assert c == (1, 12) and p[-1] == 85
            continue
        j, gain = tests[k]
        excess = p[-1]-(7*k-1)
        local = j-Q(6, 5)*(2*k-1)-gain*excess
        for i in c[:-1]:
            power = 2 if k == 9 and i > 1 else 1
            if k == 11 and i == 1:
                power = 0
            j += power
            assert Q(p[-1], 7*i-1)*(power-Q(6, 5)*(2*i-1)) > local
        assert j <= 11
    assert count == 14
    assert [c for c in parts(12) if len(c) > 1 and
            sum(bound[i]//17*17 for i in c) >= 85] == [(1, 11), (3, 9), (5, 7)]
    assert all(pow(-a, 5, P) != 1 for a in (1, 10, pow(10, -1, P)))
    for k, l, n, val in [(11, 1, 69, 11), (9, 3, 52, 7), (7, 5, 35, 1)]:
        assert n % P == 1 and k+l == 12
        i = 7*k-n
        assert comb(7*l+i-1, i) % P == val
    assert Q(6, 5)*23-17 == Q(53, 5)


if __name__ == "__main__":
    unbalanced()
    fourteen()
    seventeen()
    balanced()
    print("Eight top rows, local columns, pole bounds and all 14 balanced tests verified.")
