"""Verify the finite Laurent identities for the inherited three-strand example.

Lee, arXiv:2405.16607v3, Definition 4.8 and proof of Theorem 1.1, p. 32.
All inputs are below. The matching in profinite groups is a written proof.
"""

from itertools import combinations, permutations
from math import gcd

import sympy as sp
from sympy.polys.rings import ring

if not __debug__:
    raise SystemExit("Assertions are required.")

t = sp.Symbol("t")


def lee_product():
    # The two ellipses in Lee's display are expanded in the outside runs.
    # Read left to right, using g[r] in odd positions and g[r]^-1 in even ones.
    word = (
        [(-1, n) if n % 2 else (n, 1) for n in range(1, 10)]
        + [(-11, 8), (13, 17), (-18, 19), (25, 9), (8, 31), (-41, 17),
           (31, 46), (-38, 43), (29, 37), (-20, 23)]
        + [(-n, 1) if n % 2 else (1, n) for n in range(21, 0, -1)]
    )
    assert len(word) == 40
    R, z = ring("t", sp.ZZ)
    a, b, c, d = R.one, R.zero, R.zero, R.one
    for pos, (n, m) in enumerate(word, start=1):
        # z*m^2 times g[n/m] or its adjugate. Keep the central z^40
        # until conversion to Laurent entries, using only polynomials here.
        u, v = z*(m*m*z-n*n), z*n*m
        w, x = -n*m*(1+z+z*z), m*m-z*n*n
        assert u*x-v*w == (m**4+m*m*n*n+n**4)*z**2
        if pos % 2 == 0:
            u, v, w, x = x, -v, -w, u
        a, b, c, d = a*u+b*w, a*v+b*x, c*u+d*w, c*v+d*x
    content = gcd(*(entry.content() for entry in (a, b, c, d)))
    assert a*d-b*c == content**2*z**80
    assert (a.degree(), a.tail_degree()) == (60, 20)
    return sp.Matrix(2, 2, [(entry.quo_ground(content).as_expr()/t**40).expand()
                            for entry in (a, b, c, d)])


def same(left, right):
    assert (left-right).applyfunc(sp.expand).is_zero_matrix


def laurent(matrix):
    result = matrix.applyfunc(lambda f: sp.cancel(f).expand())
    for entry in result:
        sp.Poly(entry*t**100, t, domain=sp.ZZ)
    return result


def star(matrix):
    return matrix.T.subs(t, 1/t)


def main():
    product = lee_product()
    a, b = product[0, :]
    phi = 1+t+1/t
    same(product, sp.Matrix([[a, b], [-phi*b.subs(t, 1/t), a.subs(t, 1/t)]]))
    assert sp.expand(product.det()) == 1
    assert (a.subs(t, 1), b.subs(t, 1), a.subs(t, -1), b.subs(t, -1)) == (1, 0, 1, 0)
    assert [f.diff(t).subs(t, j) for j in (1, -1) for f in (a, b)] == [-12, -4, -900, 900]
    print("Lee's 40 factors, normalized determinant, orientation and endpoint data passed")

    # Move the factor -phi to the upper right by diagonal conjugation.
    # This preserves the order of the g[r] factors.
    S = sp.Matrix([[1, 1], [0, 1+t]])
    G2 = sp.Matrix([[1+t, -1], [-t, 1+t]])
    same(star(S)*G2*S, (1+t)*sp.diag(1, phi))
    change = sp.diag(-phi, 1)
    column = sp.Matrix([[a, -phi*b], [b.subs(t, 1/t), a.subs(t, 1/t)]])
    same(change*product, column*change)
    L = laurent(S*column*S.inv())
    same(star(L)*G2*L, G2)
    assert sp.expand(L.det()) == 1
    assert L.subs(t, 1) == sp.eye(2)
    assert L.subs(t, -1) == sp.Matrix([[1, 3600], [0, 1]])
    assert L.diff(t).subs(t, 1) == sp.Matrix([[-8, 16], [8, 8]])

    # Extend from three to four strands in Salter's unreduced convention.
    R3 = sp.eye(3)[:, :2]-sp.eye(3)[:, 1:]
    basis = R3.row_join(sp.Matrix([1, t, t**2]))
    lift = laurent(basis*sp.diag(L, 1)*basis.inv())
    H = sp.diag(lift, 1)
    J = sp.Matrix(4, 4, lambda i, j: 1 if i == j else -t if i > j else -1/t)
    fixed = sp.Matrix([1, t, t**2, t**3])
    same(H*fixed, fixed)
    same(star(H)*J*H, J)
    assert H.subs(t, 1) == sp.eye(4)
    R = sp.eye(4)[:, :3]-sp.eye(4)[:, 1:]
    D = laurent(R[:3, :].inv()*(H*R)[:3, :])
    same(R*D, H*R)
    same(D[:2, :2], L)
    assert D[2, :] == sp.Matrix([[0, 0, 1]])
    for entry in D-sp.eye(3):
        assert sp.rem(t**100*entry, (t**2+1)*(t**2-t+1), t) == 0
    print("Integral Salter lift, order three and fourth roots passed")

    # The coefficients are ordered by the pairs 12,13,14,23,24,34.
    links = [-8, 8, 0, 0, 0, 0]
    laplacian = sp.zeros(4)
    for (i, j), n in zip(combinations(range(4), 2), links, strict=True):
        v = sp.eye(4)[:, i]-sp.eye(4)[:, j]
        laplacian += n*v*v.T
    assert H.diff(t).subs(t, 1) == laplacian
    X = sp.Matrix([[1, 2], [0, 1]])
    assert X**1800 == L.subs(t, -1)
    discrepancy = (1800-(links[0]-links[1]), -(links[3]-links[1]))
    assert discrepancy == (1816, 8)
    orbit = [(x-z, y-z) for x, y, z in permutations((*discrepancy, 0))]
    assert all(x % 8 == y % 8 == (x+y) % 3 == 0 for x, y in orbit)
    assert gcd(*(a*d-b*c for (a, b), (c, d) in combinations(orbit, 2))) == 8**2*3
    print("Six pair coefficients, discrepancy (1816, 8) and orbit index 192 passed")


if __name__ == "__main__":
    main()
