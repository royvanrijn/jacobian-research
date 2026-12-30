"""Exact matrix identities and controls for the four-braid band arguments."""

from itertools import product

import sympy as sp

if not __debug__:
    raise SystemExit("Assertions are required.")

t = sp.Symbol("t")
I = sp.eye(3)
A = sp.Matrix([[-t, 1, 0], [0, 1, 0], [0, 0, 1]])
B = sp.Matrix([[1, 0, 0], [t, -t, 1], [0, 0, 1]])
C = sp.Matrix([[1, 0, 0], [0, 1, 0], [0, t, -t]])
X = A * C.inv()
Y = B * X * B.inv()
d = 1 + t + 1/t


def equal(left, right):
    assert (left - right).applyfunc(sp.cancel).is_zero_matrix


def degree(value):
    num, den = sp.fraction(sp.cancel(value))
    assert num != 0
    return sp.degree(num, t) - sp.degree(den, t)


def check_models():
    H = sp.Matrix([[1, -1/(1+t), 0], [-t/(1+t), 1, -1/(1+t)], [0, -t/(1+t), 1]])
    for i, g in enumerate((A, B, C)):
        equal(g.T.subs(t, 1/t) * H * g, H)
        equal(g, I - (1+t)*I[:, i]*H[i, :])
    for a, c in product((-1, 1), repeat=2):
        L = A**a * C**c
        assert (I - L).det() == 0
        det = t**((a+c)//2 - 1) * (1+t) * (1+t**2)
        assert sp.cancel((I - L*B).det() - det) == 0
    delta = A*C*B
    equal(delta**4, t**4 * I)
    equal(delta**2 * A, C * delta**2)
    equal(delta**2 * B, B * delta**2)
    q = I[:, 1]
    ell = t + 1/t - 1
    for m in (X, X.inv()):
        assert sp.cancel((q.T*H*m*q)[0]) == 0
        assert sp.cancel((q.T*H*m**2*q)[0] - ell) == 0
    h = (A*B)**3
    equal((h*C)**2, t**4 * A**2)
    equal(h**2, t**4 * Y*X.inv()*Y.inv()*X)
    assert sp.cancel((H*h)[2, 2] - t*ell) == 0
    a, b = A[:2, :2].subs(t, -1), B[:2, :2].subs(t, -1)
    for i, j, k, n in [(1, 1, 0, 0), (1, -1, 0, 2), (-1, 1, 2, -2),
                       (-3, 1, 2, -2), (-1, 1, 0, 4), (-5, 1, 4, -16), (3, 1, -2, -6)]:
        assert (a*b**i*a**j*b**k).trace() == n
    print("Hermitian form, smoothing models, central elements and seven folded controls passed")


def check_residues():
    a, b = A[:2, :2].subs(t, -1), B[:2, :2].subs(t, -1)
    j = sp.Symbol("j", integer=True)
    power = lambda g, k: sp.eye(2) + k*(g - sp.eye(2))
    N = sp.expand(power(a, -j) * b * a**-2 * power(b, j))
    assert N == sp.Matrix([[1+3*j+3*j**2, -2-3*j], [-1-3*j, 3]])
    J = sp.Matrix([[0, 1], [-1, 0]])
    R = J * (sp.eye(2) - N).adjugate()
    assert (2-N.trace()).subs(j, 2) % 5 == 0
    assert -R[0, 0].subs(j, 2) % 5 not in {i**2 % 5 for i in range(5)}
    # Test the diagonal lift modulo 2|m| and the mixed term on unknot controls.
    for i, s, k in [(1, 1, 0), (-1, 1, 2), (-3, 1, 2), (-1, 1, 0),
                    (-5, 1, 4), (3, 1, -2)]:
        N = a*b**i*a**s*b**k
        m = 2 - N.trace()
        sign = (-1)**((2+i+s+k)//2)
        R = J * (sp.eye(2) - N).adjugate()
        assert any((R[0, 0]-m-sign*x*x) % (2*m) == 0
                   and (R[1, 1]-m-sign*y*y) % (2*m) == 0
                   and (R[0, 1]-sign*x*y) % m == 0
                   for x, y in product(range(abs(m)), repeat=2))
    print("Symbolic obstruction modulo five and six nonsingular residue controls passed")


def check_degrees():
    U = sp.Matrix([[1/t, 0, 1/(1+t)], [0, 0, 1], [0, 1, t/(1+t)]])
    V = B * U * sp.diag(1, 1, 1/t)
    for D, S in ((X, U), (Y, V)):
        equal(D*S, S*sp.diag(-t, -1/t, 1))
    # Row-major degrees for the two changes, then H+, H-, J+, J- in each basis.
    matrices = [U.inv()*V, V.inv()*U]
    for S in (U, V):
        matrices.extend(S.inv()*m*S for m in (B**2, B**-2, B.inv()*A*C, B*A*C))
    expected = [
        [-1,0,0, 0,-1,0, 0,0,0], [0,-1,0, -1,0,0, 0,0,0],
        [1,1,2, 1,1,2, 1,1,2], [0,-1,0, -1,0,0, -1,-1,-1],
        [1,0,0, 0,1,0, 0,0,-1], [0,1,1, 1,0,1, 1,1,1],
        [1,1,1, 1,1,1, 2,2,2], [0,-1,-1, -1,0,-1, 0,0,-1],
        [0,1,1, 1,0,1, 1,1,1], [0,1,1, 1,0,1, 1,1,1],
    ]
    tables = []
    for m, flat in zip(matrices, expected, strict=True):
        table = m.applyfunc(degree)
        assert list(table) == flat
        for line in [*table.tolist(), *table.T.tolist()]:
            assert max(line) - min(line) <= 1
        tables.append(table)
    for i, j, k in product(range(2), repeat=3):
        assert tables[k][i, j] + tables[1-k][1-j, 1-i] == -1
    print("90 nonzero degrees and all local degree comparisons passed")


def check_examples():
    for eps, first, powers in product((1, -1), (0, 1), [(3,), (-3,), (3, -4)]):
        W = I
        for i, m in enumerate(powers):
            W = (W * (X, Y)[(first+i) % 2]**m).applyfunc(sp.cancel)
        base = B**eps*A*C
        knot = W*B**(2*eps)*W.inv()*B**(-eps)*A*C
        value = sp.cancel(1 + t**((3+eps)//2)*d*(knot-base).trace()/(1+t))
        target = 2*sum(map(abs, powers))-len(powers)+(4+first if eps == 1 else 2)
        assert degree(value) == target
        assert value.subs(t, 1) == 1 and value.diff(t).subs(t, 1) == 0
    print("12 signed one- and two-block Jones degree controls passed")


if __name__ == "__main__":
    check_models()
    check_residues()
    check_degrees()
    check_examples()
