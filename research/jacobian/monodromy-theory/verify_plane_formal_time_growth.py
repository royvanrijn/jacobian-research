#!/usr/bin/env python3
"""Check finite jets by polynomial division, without the graph or integral formulas."""

import sympy as sp
from flint import fmpq, fmpq_mat, nmod_mat

x, y, w = sp.symbols("x y w")


def powers(n, degree):
    return [(i-j, j) for i in range(degree+1) for j in range(min(n, i+1))]


def pencil(polynomial, cap):
    """Matrices for the reduced Jacobian and its quotient by the monic input."""
    p = sp.Poly(polynomial, x, y, domain=sp.QQ)
    n = p.total_degree()
    terms = {ij: fmpq(int(a.p), int(a.q)) for ij, a in p.terms()}
    assert terms[0, n] == 1
    bound = n + cap - 2
    basis = powers(n, cap)[1:]
    labels = {ij: i for i, ij in enumerate(powers(n, bound))}
    a = fmpq_mat(len(labels), len(basis))
    b = fmpq_mat(len(labels), len(basis))
    for j, (u, v) in enumerate(basis):
        column = {(i+u-1, k+v-1): z*(i*v-k*u)
                  for (i, k), z in terms.items() if i*v != k*u}
        # y-degree < 2n before division, so the quotient itself is reduced.
        for high in range(2*n-2, n-1, -1):
            for i in range(bound-high+1):
                c = column.get((i, high), 0)
                if c:
                    b[labels[i, high-n], j] = c
                    for (l, k), z in terms.items():
                        key = (i+l, high-n+k)
                        column[key] = column.get(key, 0) - c*z
        for key, z in column.items():
            if z:
                a[labels[key], j] = z
    return basis, a, b


def pivot_rows(a):
    # The prime only selects a square block. All solves and checks use Q.
    p = 65537
    entries = [int(c.p)*pow(int(c.q), -1, p) % p for c in a.transpose().entries()]
    tr, rank = nmod_mat(a.ncols(), a.nrows(), entries, p).rref()
    assert rank == a.ncols()
    pivots = []
    i = 0
    for j in range(rank):
        while tr[j, i] == 0:
            i += 1
        pivots.append(i)
        i += 1
    return pivots


def jets(polynomial, cap, length):
    basis, a, b = pencil(polynomial, cap)
    rows = pivot_rows(a)
    block = fmpq_mat([[a[i, j] for j in range(a.ncols())] for i in rows])
    rhs = fmpq_mat(a.nrows(), 1)
    rhs[0, 0] = 1
    degrees = []
    for _ in range(length):
        chosen = fmpq_mat([[rhs[i, 0]] for i in rows])
        q = block.solve(chosen, algorithm="dixon")
        assert block*q == chosen
        if a*q != rhs:
            return degrees, "inconsistent"
        degrees.append(max(sum(basis[j]) for j in range(len(basis)) if q[j, 0]))
        rhs = -b*q
        if not any(rhs.entries()):
            return degrees, "terminates"
    return degrees, "prefix"


def graph(k, lower):
    X = x+y
    W = X*(X*y+1)+1
    if lower:
        F, B = w**(2*k)-1, -2*k*w**k
    else:
        F, B = (w-1)*w**(2*k-1), -((2*k*w-1)/(2*k-1))**k
    A = sp.cancel(F/(w-1))
    C = sp.cancel((A+B)/(w-1))
    return y*A.subs(w, W)+(X*y+1)*C.subs(w, W)


def verify():
    assert jets(y+(x+y**2)**2, 5, 2) == ([2], "terminates")
    for k in (2, 3, 5):
        n = 6*k-2
        upper = graph(k, False)
        result = jets(upper, n+1, 3)
        assert result == ([n-1, n+1], "inconsistent")
        print("upper", k, n+1, result, flush=True)
        if k <= 3:
            for lower in (False, True):
                start = 3*(k+1) if lower else n-1
                expected = [start+2*i for i in range(5)]
                result = jets(graph(k, lower), expected[-1], 5)
                assert result == (expected, "prefix")
                print("lower" if lower else "upper", k, expected[-1], result, flush=True)
    print("All formal time controls passed.")


if __name__ == "__main__":
    verify()
