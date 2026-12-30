"""Exact controls for the trace-six crossing centralizer and Pell argument."""

from itertools import product

import sympy as sp

if not __debug__:
    raise SystemExit("Assertions are required.")

t = sp.Symbol("t")
I = sp.eye(3)
A = sp.Matrix([[-t, 1, 0], [0, 1, 0], [0, 0, 1]])
B = sp.Matrix([[1, 0, 0], [t, -t, 1], [0, 0, 1]])
C = sp.Matrix([[1, 0, 0], [0, 1, 0], [0, t, -t]])
T = A.inv() * B**2 * C
c = t + 1/t
Y = sp.diag(-t, 1)
Z = sp.Matrix([[1-c, -c*(t-1)], [1-1/t, c-1]])
G = (Z * Y * Z * Y.inv()).applyfunc(sp.cancel)


def equal(left, right):
    assert (left - right).applyfunc(sp.cancel).is_zero_matrix


def check_model():
    a, b = A[:2, :2].subs(t, -1), B[:2, :2].subs(t, -1)
    n = a.inv() * b**2 * a * b**-2
    assert n == sp.Matrix([[7, 2], [-4, -1]])
    assert b.inv() * n * b == a**2 * b**-2
    q, v, r = I[:, 1], sp.ones(3, 1), sp.Matrix([t, t-1, -1])
    S = sp.Matrix.hstack(q, v, r)
    K = sp.Matrix.hstack(q, T*q, T.inv()*q)
    assert sp.cancel(K.det() - (t-1)*(t**2+1)/t**2) == 0
    assert S.det() == 1+t
    H = sp.Matrix([[1+t, -1, 0], [-t, 1+t, -1], [0, -t, 1+t]])/(1+t)
    equal(S.T.subs(t, 1/t)*H*S, sp.diag(1, 1, c))
    x = C * A.inv()
    equal(x.inv()*q, v)
    equal(S.inv()*x.inv()*B*x*S, sp.diag(1, Y))
    equal(S.inv()*(A*C*B)**2*S, sp.diag(-t**2, t**2*Z))
    equal(Z**2, sp.eye(2))
    palindrome = "lbl" + "bLb" + "lbl"
    word = palindrome + "BLBLB" + palindrome
    letters = {"l": T, "L": T.inv(), "b": B, "B": B.inv()}
    W = I
    for letter in word:
        W = (W * letters[letter]).applyfunc(sp.expand)
    equal(S.inv()*W*S, sp.diag(-t**5, t**4*G**2))
    print("Model, orthogonal basis and centralizer word passed")


def check_pell():
    assert sp.cancel(G.det() - 1) == 0
    assert sp.cancel(G.trace() - (c**3 - 4*c + 2)) == 0
    E = sp.diag(1, -1)
    assert (Z.subs(t, -1)*E)**2 == sp.Matrix([[17, 24], [12, 17]])
    P = sp.Matrix([[-c*(c-2), -2*t*c*(c-1)], [-2*(c-1)/t, c*(c-2)]])
    equal(G-G.inv(), (t-1/t)*P)
    equal(P.T.subs(t, 1/t)*sp.diag(1, c), sp.diag(1, c)*P)
    f = c*(c**3-4*c+4)
    equal(P**2, f*sp.eye(2))
    assert sp.cancel(G.trace()**2 - (c**2-4)*f - 4) == 0
    print("Trace, quadratic term and Pell identities passed")


def compositions(total, size):
    if size == 1:
        yield (total,)
        return
    for i in range(1, total-size+2):
        for rest in compositions(total-i, size-1):
            yield (i, *rest)


def check_cyclic_words():
    # Projective trace at one exact specialization is a necessary test only.
    def invariant(matrix):
        return matrix.trace()**2 / matrix.det()

    target = invariant(G.subs(t, 7)**2)
    factors = {j: Z.subs(t, 7)*Y.subs(t, 7)**j for j in range(-10, 11) if j}
    survivors = set()
    count = 0
    for size in range(1, 5):
        for parts in compositions(12-2*size, size):
            for signs in product((-1, 1), repeat=size):
                word = tuple(i*s for i, s in zip(parts, signs, strict=True))
                matrix = sp.eye(2)
                for j in word:
                    matrix = matrix * factors[j]
                count += 1
                if invariant(matrix) == target:
                    survivors.add(word)
    assert count == 126
    assert survivors == {(-1, 1, -1, 1), (1, -1, 1, -1)}
    print(f"Of {count} signed tuples of span 12, two survive the t=7 test")


if __name__ == "__main__":
    check_model()
    check_pell()
    check_cyclic_words()
