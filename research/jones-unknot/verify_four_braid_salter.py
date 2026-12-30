"""Laurent identities for Salter's targets and the two rotation tests."""

from math import gcd

import sympy as sp

from verify_four_braid_bands import A, B, C, I, equal, t
from verify_four_braid_image import F, G, S, V as T, Y, Z, delta, remainder, x

if not __debug__:
    raise SystemExit("Assertions are required.")


def star(matrix):
    return matrix.T.subs(t, 1/t)


def zero(expr):
    assert sp.cancel(expr) == 0


def check_targets():
    e = sp.eye(4)
    one = sp.ones(4, 1)
    H = sp.diag(1, t, t**2, t**3)
    J = sp.Matrix(4, 4, lambda i, j: 1 if i == j else (-t if i > j else -1/t))
    u = H*one
    R = e[:, :3]-e[:, 1:]
    h = 1+t+t**2+t**3
    r = sp.Matrix([1, 1+t, 1+t+t**2])
    equal(J*u, -t*(1+t)*one)
    equal(J.T*H.inv()*J*H, (1+t)*(1+1/t)*e)
    equal(star(R)*J*R, (1+1/t)*G)
    equal(R*r, u-h*e[:, 3])
    equal(G*r, h*I[:, 2])
    zero(R.row_join(u).det()-h)
    assert R.row_join(e[:, 3]).det() == 1
    for i, g in enumerate((A, B, C)):
        lee = e.copy()
        lee[i:i+2, i:i+2] = sp.Matrix([[1-t, t], [1, 0]])
        salter = H*lee*H.inv()
        equal(salter, lee.T)
        equal(salter*R, R*g)
        equal(salter*u, u)
        equal(star(salter)*J*salter, J)
        equal(lee.subs(t, 1/t)*J*lee.T, J)
    equal((A*B*C)**4, t**4*I)
    # Scalar isometries with the wrong integral lift.
    for sign in (-1, 1):
        for j in range(4):
            assert (sp.rem(1-sign*t**j, h, t) == 0) == (sign == 1 and j == 0)
    print("Both conventions, integral lift criterion and central scalars passed")


def check_reflection():
    p = S*sp.Matrix([0, 1-t-1/t, 1/t-1])
    U = I-p*star(p)*G
    zero(S.det()-1-t)
    equal(x*S[:, 1], I[:, 1])
    equal(T, I-S[:, 1]*star(S[:, 1])*G)
    eta = sp.Matrix([1, 1+t, 1+t+t**2])
    equal((U-I)*eta, -(1+t)*(1+t**2)*p*star(p)[0, 2])
    # The scalar in the original conjugator would obstruct its own lift.
    radical = eta.subs(t, sp.I)
    w0 = B.subs(t, sp.I)**-14*T.subs(t, sp.I)**-35*U.subs(t, sp.I)
    equal(w0*radical, radical)
    equal((-sp.I)**14*w0*radical, -radical)
    equal(star(p)*G*p, sp.Matrix([[1+t]]))
    equal(star(U)*G*U, G)
    zero(U.det()+t)
    equal(U*S, S*sp.diag(1, F))
    equal(U*B, B*U)
    equal(U.subs(t, 1), T.subs(t, 1))
    equal(U.subs(t, -1), I-sp.Matrix([5, 7, 5])*sp.Matrix([[7, 0, -7]]))
    equal(B*S, S*sp.diag(-t, 1, 1))
    equal(T*S, S*sp.diag(1, Y))
    equal(delta*S, t**2*S*sp.diag(-1, Z))
    for value in (1, -1):
        equal(B.subs(t, value)**-14*T.subs(t, value)**-35*U.subs(t, value), I)
    for d in (10, 18):
        # The conjugating braid sends the root of T to a unit multiple of p.
        modulus = sp.cyclotomic_poly(d, -t)
        diff = T**(d//2)*delta*S[:, 1]+t**2*p
        assert all(remainder(f, modulus) == 0 for f in diff)
    print("Integral reflection, normalized conjugator at ±1 and both specialized lifts passed")


def check_disk():
    a, b = A[:2, :2], B[:2, :2]
    pi = sp.Matrix([[1, 0, -1], [0, 1, 0]])
    for g, folded in ((A, a), (B, b), (C, a)):
        equal(pi*g.subs(t, -1), folded.subs(t, -1)*pi)
    equal((a*b)**3, t**3*sp.eye(2))
    equal((a*a*b)**2, t**3*sp.eye(2))
    q = -t
    X = q+1/q
    H = G[:2, :2]/(1+t)
    P = sp.Matrix([[0, 1], [1, t/(1+t)]])
    L = a*b**4*a*b**-4
    equal(star(P)*H*P, sp.diag(1, (1-X)/(2-X)))
    equal(b*P, P*sp.diag(q, 1))
    equal(star(L)*H*L, H)
    zero(L.det()-q**2)
    zero(L.trace()/q+X*(X**3+X**2-2*X-1))
    zero(L[0, 1]-(t-1)/t**2)
    M = P.inv()*L*P/q
    m2 = (2+X)*(X-1)/(2-X)
    zero(M[1, 0]*M[1, 0].subs(t, 1/t)*(X-1)/(2-X)-m2)
    zero(M[0, 0]*M[0, 0].subs(t, 1/t)-1-m2)
    for d, k, j in ((10, 5, 2), (18, 3, 6)):
        assert d//gcd(48, d) == k and -48 % d == j
        comm = b**j*L*b**-j*L.inv()
        zero(comm.trace()-2-(2-q**j-q**-j)*m2)
    print("Projective folds, disk coordinates, rotation orders and traces passed")


def check_limits():
    for i, sign in ((0, -1), (2, 1)):
        equal(x*I[:, i], (-t)**sign*I[:, i])
        equal(G[i, :]*x, (-t)**sign*G[i, :])
    assert x.subs(t, 1)**2 == I
    j = sp.Symbol("j", integer=True)
    bpower = I+j*(B.subs(t, -1)-I)
    assert (B.subs(t, -1)-I)**2 == sp.zeros(3)
    assert (G.subs(t, -1)*bpower).extract([0, 2], [0, 2]) == sp.Matrix([[j, -j], [-j, j]])
    print("Extremal spectral projections and cross terms for the free approximants passed")


if __name__ == "__main__":
    check_targets()
    check_reflection()
    check_disk()
    check_limits()
