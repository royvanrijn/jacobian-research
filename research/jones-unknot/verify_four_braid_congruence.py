"""Finite starting lattices for the four-strand congruence theorem."""

from itertools import combinations, product

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from verify_four_braid_bands import A, B, C, I, t

if not __debug__:
    raise SystemExit("Assertions are required.")


def triple(m):
    return sp.diag(m, m, m)


def matrices(T):
    """Substitute the multiplication matrix T for t in the Burau generators."""
    def evaluate(m):
        assert m.diff(t, 2).is_zero_matrix
        return sp.kronecker_product(m.subs(t, 0), sp.eye(T.rows)) + sp.kronecker_product(m.diff(t), T)

    return tuple(map(evaluate, (A, B, C)))


def comm(a, b):
    return a*b*a.inv()*b.inv()


def smith(columns):
    m = sp.Matrix.hstack(*(v.reshape(v.rows*v.cols, 1) for v in columns))
    return [abs(i) for i in smith_normal_form(m, domain=sp.ZZ).diagonal() if i]


def check_collision():
    # Integral action on 1,...,t^7 modulo f². P = f/t².
    f = (t+1)**2*(t**2-t+1)
    T = sp.zeros(8)
    T[1:, :7] = sp.eye(7)
    T[:, 7] = -sp.Matrix(sp.Poly(f**2, t).all_coeffs()[:0:-1])
    F = T**4+T**3+T+sp.eye(8)
    assert T.det() == 1 and F**2 == sp.zeros(8)
    a, b, c = matrices(T)
    x = c*a.inv()
    y = b*x*b.inv()
    u = comm(x, y)
    embed = triple(sp.eye(8)[:, :4])
    mult = triple(F)*embed
    divide = triple(F[:4, :4].inv()*sp.eye(8)[:4, :])

    def coefficient(w):
        # Recover multiplication by (w−I)/P on three copies of Z[t]/f.
        target = triple(T**2)*(w-sp.eye(24))*embed
        d = divide*target
        assert mult*d == target
        return d

    def check(ms, expected):
        # Taking the image of 1 in each input block faithfully records entries.
        cs = [m[:, ::4] for m in ms]
        assert smith(cs) == expected
        project = triple(sp.Matrix([[1, 0, -1, -1], [0, 1, 1, 0]]))
        assert smith(project*v for v in cs) == [1]*8

    hs = [comm(g**2, comm(h**2, u)) for g, h in product((x, y), repeat=2)]
    ds = [coefficient(v*h*v.inv()) for v in (sp.eye(24), a, b, a*a, a*b, b*a, b*b) for h in hs]
    check(ds, [1]*8+[4]*2+[16]*5+[32])
    check([a*b-b*a for a, b in combinations(ds, 2)], [1]*8+[128]*5+[512]*2+[1024])
    print("Combined lattice and brackets have rank 16 with 2-primary indices, projection saturated at rank 8")


def check_two():
    # Over F2[s]/s^10 with t = 1+s. At n=2 we need the term of degree 9.
    one = sp.eye(10)
    s = sp.zeros(10)
    s[1:, :9] = sp.eye(9)
    T = one+s
    a, b, c = matrices(T)

    def bracket(g, h):
        return (g*h*g.inv_mod(2)*h.inv_mod(2)) % 2

    x = c*a.inv_mod(2) % 2
    y = b*x*b.inv_mod(2) % 2
    u = bracket(x, y)
    letters = dict(A=a**2, B=b**2, C=c**2, x=x, y=y)
    seeds = dict(v=bracket(x, u), w=bracket(y, u))
    g = one+T+T**2
    basis = sp.eye(30)
    basis[:10, 20:] = g.inv_mod(2)
    basis[10:20, 20:] = (one+T)*g.inv_mod(2)
    j = sp.Matrix.vstack(sp.Matrix.hstack(one+T, -one), sp.Matrix.hstack(-T, one+T))
    right = sp.diag(j.inv_mod(2), one)
    left = basis.inv_mod(2)

    def row(name, n):
        m = seeds[name[-1]]
        for op in name[-2::-1]:
            m = bracket(letters[op], m)
        h = left*(m-sp.eye(30))*basis*right*triple(T**n) % 2
        # In characteristic two v=s and dv=s^4/g. Cancel by reading
        # coefficients after the indicated shifts, without inverting s.
        top = sp.diag(g, g)*h[:20, [0, 10]] % 2
        low = h[20:, [0, 10]]
        k = 2*n+4
        assert top[:k, :].is_zero_matrix and top[10:10+k, :].is_zero_matrix
        assert low[:k-3, :].is_zero_matrix and top[k, 0] == top[10+k, 1] == 0
        return [top[k+1, 0], top[11+k, 1], top[k, 1], top[k+1, 1],
                *low[k-3, :], *low[k-2, :]]

    first = "Av Aw Bv Cw Ayw Bxv Bxw Cxw".split()
    second = "AABv ABAw ACBv BAAw BABv BCBv CBAv CBAw".split()
    assert all(w[2:] in first for w in second)
    for n, names in enumerate((first, second), 1):
        m = sp.Matrix([row(name, n) for name in names])
        assert m.det() % 2 == 1
        assert sp.Matrix([*m.tolist()[:-1], m.tolist()[0]]).det() == 0
        print(f"Dyadic layer {n} has rank 8:", *(''.join(map(str, r)) for r in m.tolist()))


def check_seeds():
    x = C*A.inv()
    y = B*x*B.inv()
    u = comm(x, y).applyfunc(sp.cancel)
    basis = sp.Matrix([[-1, 1, 1], [0, 0, 2], [1, 1, 1]])
    assert basis.T*sp.Matrix([[2, -1, 0], [-1, 2, -1], [0, -1, 2]])*basis == 4*I
    entries = []
    for h, row in ((x, [0, 1, 0]), (y, [1, 1, -1])):
        v = comm(h, u).applyfunc(sp.cancel)
        assert v.subs(t, 1) == v.subs(t, -1) == I
        assert v.diff(t).subs(t, -1) == 6*sp.Matrix([1, 0, 1])*sp.Matrix([row])
        for g in (x, y):
            m = basis.inv()*comm(g, v).applyfunc(sp.cancel).diff(t).subs(t, 1)*basis
            assert m == m.T and m.diagonal().is_zero_matrix
            entries.append([m[0, 1], m[0, 2], m[1, 2]])
    assert smith(sp.Matrix(r) for r in entries) == [8]*3
    print("Radical derivatives at -1 and the three off-diagonal directions at 1 passed")


def check_unreduced():
    e = sp.eye(4)
    roots = [t**(-j)*(t*e[:, j]-e[:, j+1]) for j in range(3)]
    basis = sp.Matrix.hstack(*roots, sp.ones(4, 1))
    assert sp.cancel(basis.det()*t**3-(1+t+t**2+t**3)) == 0
    for j, reduced in enumerate((A, B, C)):
        generator = e.copy()
        generator[j:j+2, j:j+2] = sp.Matrix([[1-t, t], [1, 0]])
        assert (generator*basis-basis*sp.diag(reduced, 1)).applyfunc(sp.cancel).is_zero_matrix
    print("Unreduced change of basis and denominator passed")


if __name__ == "__main__":
    check_seeds()
    check_collision()
    check_two()
    check_unreduced()
