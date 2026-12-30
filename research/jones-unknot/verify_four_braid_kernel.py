"""Finite identities for the two four-strand closures. No finite-depth inference."""

from itertools import combinations

import sympy as sp

from verify_four_braid_bands import A, B, C, I, t
from verify_four_braid_image import G, S, V as T, clean, remainder, x

if not __debug__:
    raise SystemExit("Assertions are required.")


def comm(a, b):
    return clean(a*b*a.inv()*b.inv())


def same(a, b):
    assert clean(a-b).is_zero_matrix


def main():
    p = S*sp.Matrix([0, 1-t-1/t, 1/t-1])
    U = I-p*p.T.subs(t, 1/t)*G
    D = clean(t**16 * B**-14 * T**-35 * U)
    y = clean(B*x*B.inv())
    u = comm(x, y)
    v, w, z = (comm(g, u) for g in (x, y, x*y))
    words = (D, u, v, w, z)
    basis = sp.Matrix([[1, 0, 1], [0, 1, 0], [0, 0, 1]])

    def minus(m):
        return basis.inv()*m.subs(t, -1)*basis

    same(minus(x), sp.Matrix([[1, 0, 0], [0, 1, 0], [0, -1, 1]]))
    same(minus(y), sp.Matrix([[1, 0, 0], [0, 1, 0], [-1, -1, 1]]))
    a, b = [m[:2, :2] for m in (A, B)]
    a0, b0 = a.subs(t, -1), b.subs(t, -1)
    same(minus(A), sp.diag(a0, 1))
    same(minus(B), sp.diag(b0, 1))
    X, Y = a0**2, b0**2
    h = comm(X, Y)
    assert h == sp.Matrix([[13, 8], [8, 5]])
    for g in X, Y:
        assert (h*g-g*h) % 16 == sp.zeros(2)
    assert h**4 % 16 == sp.eye(2) and h % 8 == 5*sp.eye(2)
    i = sp.I
    same((a.subs(t, i)**2*b.subs(t, i)**2)**2, -sp.eye(2))
    print("Classical squares, translations, mod 16 commutator and i action passed")

    roots = sp.eye(4)[:, :3]-sp.eye(4)[:, 1:]
    edges = list(combinations(range(4), 2))

    def laplacian(links):
        total = sp.zeros(4)
        for (r, s), k in zip(edges, links, strict=True):
            column = sp.eye(4)[:, r]-sp.eye(4)[:, s]
            total += k*column*column.T
        return total

    for j, m in enumerate((A, B, C)):
        edge = sp.eye(4)[:, j]-sp.eye(4)[:, j+1]
        same(roots*(m**2).diff(t).subs(t, 1), edge*edge.T*roots)

    jets = ((-2, -102, 0), (-2, 6, 6), (0, 0, 6), (0, 6, 6), (0, 6, 12))
    links = ((3, 3, -13, -3, 5, 5), (-1, 1, 1, -1, -1, 1),
             (0, -2, -2, 2, 2, 0), (2, 0, -2, 2, 0, -2), (2, -2, 0, 0, 2, -2))
    rho = t**2-t+1
    rad = sp.Matrix([1, 1+i, i])
    q = sp.Matrix.hstack(I[:, :2], rad)
    for j, (m, (c, r, s), row) in enumerate(zip(words, jets, links, strict=True)):
        same(m.subs(t, 1), I)
        same(roots*m.diff(t).subs(t, 1), laplacian(row)*roots)
        same(minus(m), I)
        same(minus(m.diff(t)), sp.Matrix([[c, 0, 0], [0, c, 0], [r, s, -2*c]]))
        assert all(remainder(f, rho) == 0 for f in m-(t**2 if j < 2 else 1)*I)
        value = q.inv()*m.subs(t, i)*q
        same(value[:, 2], I[:, 2])
        same(value[:2, :2], (-1 if j < 2 else 1)*sp.eye(2))

    R = sp.Matrix([[1, -1, -17, 18, 0]])
    J = sp.Matrix([[0, 0, 1, 1, -1]])
    assert R*sp.Matrix(jets) == J*sp.Matrix(jets) == sp.zeros(1, 3)
    assert R*sp.Matrix(links) == sp.Matrix([[40, 36, -16, 0, -28, -32]])
    assert J*sp.Matrix(links) == sp.Matrix([[0, 0, -4, 4, 0, 0]])
    perm = [0, 1, 3, 2]
    cols = [edges.index(tuple(sorted((perm[r], perm[s])))) for r, s in edges]
    assert (R*sp.Matrix(links)-(J*sp.Matrix(links))[:, cols]) % 8 == sp.zeros(1, 6)
    assert R*sp.Matrix(links) % 8 != sp.zeros(1, 6)
    print("Five simultaneous jet and value rows and both corrections passed")


if __name__ == "__main__":
    main()
