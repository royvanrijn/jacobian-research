#!/usr/bin/env python3
"""Exact finite controls for the merger kernel. No all-order inference.

Python 3, SymPy 1.14.0. Compare direct falling factorials with the
logarithmic-derivative and slot recurrences in (13) through (16).
"""
from fractions import Fraction as Q
from math import comb, factorial

import sympy as sp


def product(a, b):
    return [sum(a[i] * b[j-i] for i in range(j+1)) for j in range(len(a))]


def symbol(m, blocks, top):
    row = [Q(1)] + [Q(0)] * top
    for b, h in blocks:
        factor = [Q(1)]
        for k in range(1, top+1):
            factor.append(-factor[-1] * h / (k * (m*b-k+1)))
        row = product(row, factor)
    return row


def coefficients(m, blocks, top):
    result = [Q(0)] * (top+1)
    for b, h in blocks:
        row = [Q(0), 2*h/b]
        for k in range(2, top+1):
            square = sum(row[l] * row[k-l] for l in range(1, k))
            row.append(square / (2*b - Q(2*k-2, m)))
        result = [x+y for x, y in zip(result, row)]
    return result


def polynomial(row, m):
    return sp.Poly.from_dict({
        (m-2*k,): (factorial(m)//factorial(m-2*k)) * row[k]
        for k in range(m//2+1)
    }, sp.Symbol('x'))


def check_rows(n, q, c):
    # Coefficients of q^(j)/n^j in ascending order, padded for x shifts.
    row = [Q(0)] * (n+2)
    for k in range(n//2+1):
        row[n-2*k] = (factorial(n)//factorial(n-2*k))*q[k]
    derivs = [row]
    for _ in range(n+1):
        derivs.append([i*derivs[-1][i]/n for i in range(1, n+2)] + [Q(0)])
    for j in range(1, n+2):
        for d in range(n-j+1, -1, -2):
            left = derivs[j][d-1] if d else Q(0)
            right = Q(n-j+1, n) * derivs[j-1][d]
            for k in range(1, (n-j+1-d)//2 + 1):
                right += (-1)**(k-1)*c[k]*derivs[j+2*k-1][d]
            assert left == right, (n, j, d)


def check_pair(n, profile):
    blocks = [(Q(b), Q(h)) for b, h in profile]
    H = sum(h/b for b, h in blocks)
    blocks = [(b, h/(2*H)) for b, h in blocks]
    N = n+1
    top = N//2
    q, p = (symbol(m, blocks, top) for m in (n, N))
    c, upper = (coefficients(m, blocks, top) for m in (n, N))

    check_rows(n, q, c)
    log_ratio = [Q(0)] + [
        (-1)**(k-1) * Q(n, 2*k) * (c[k] - Q(n, N)**(2*k-1)*upper[k])
        for k in range(1, top+1)
    ]
    ratio = [Q(1)]
    for k in range(1, top+1):
        ratio.append(sum(j*log_ratio[j]*ratio[k-j] for j in range(1, k+1))/k)
    # Index k represents D^(2k-1) for the two odd series.
    a = [Q(0)] + [(-1)**(k-1)*c[k]/n**(2*k-1) for k in range(1, top+1)]
    B = [Q(0)] + [a[k] - Q(N, n**(2*k))*ratio[k] for k in range(1, top+1)]
    Aq, R = product(q, a), product(q, B)
    for k in range(1, top+1):
        # Coefficients in units of n!/(N-2k)! at x^(N-2k).
        assert Aq[k] == -2*k*q[k]
        assert R[k] == (N-2*k)*q[k] - N*p[k]
        if len(blocks) == 2 and all(b == 1 for b, _ in blocks):
            # Before reduction modulo q, (14) has an extra n*x*q.
            assert 8*N*R[k] == 3*N*Aq[k] + 2*q[k-1] + 2*k*(N-2*k)*q[k]
    if n >= 2:
        assert R[1] != Aq[1]  # Omission of the slot change must be detected.
    if n <= 16:
        left, right = polynomial(p, N), polynomial(q, n)
        while right.degree() > 0:
            rem = -left.rem(right)
            assert rem.degree() == right.degree()-1 and rem.LC() > 0
            left, right = right, rem.monic()


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    count = 0
    for profile in ([(1, 1), (1, 3)], [(7, 4), (Q(5, 2), 1), (1, 0)],
                    [(10**8, 2), (3*10**8, 4)], [(1, 12), (2, 3), (3, 4), (5, 7)]):
        for n in (*range(1, 17), 99, 100, 101):
            check_pair(n, profile)
            count += 1
    d = [Q(0), Q(0)]
    for j in range(2, 10):
        d.append(2*comb(j+1, 4) + sum((j-l)*Q(l, 100)*d[l-1] for l in range(2, j)))
    assert d[3] == 2 and d[5] < 31 and d[7] < 144 and d[9] < 450
    assert Q(2, 8)+Q(31, 48)+Q(144, 384)+Q(550, 3840)*Q(3, 2) < Q(3, 2)
    print(f"PASS: {count} exact kernel pairs with derivative rows, 64 Euclidean chains, path constants")


if __name__ == "__main__":
    main()
