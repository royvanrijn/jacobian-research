"""Exact controls for K4 and K5, Python 3.12 standard library.

Use the K1 coefficient order x,y,V,h. Only after polynomial_form the
second slot is q. All equalities are over Q with h indeterminate.
"""
from fractions import Fraction as F

from check_kiselev_polynomial_family import (
    V, Poly, bracket, h, operators, polynomial_form, r, x, y,
)


def restrict_zero(poly, slot):
    return Poly({key: value for key, value in poly.items() if not key[slot]})


def check():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    S, T, _ = operators()
    c = h*r**3
    K = (1 - F(15, 4)*y**2 + F(9, 8)*y**3 - F(99, 32)*y**2*(y-2)**2
         - F(1, 3)*r**2*V)
    H = K - F(1, 2)*c*y**-1
    Z = y**-1*(H**2-1)
    A, B, U = 24+r**2*S, 5184*r*T, H*Z
    assert bracket(H, y) == c and bracket(A, B) == 5184*c
    assert 216*y == B - Z*A - 12*U
    assert 72*y*Z == A**2 - Z*B - 12*H*A - 288
    assert H*U == Z + y*A - 24*y*H - 12*c
    assert 72*y*H == 12*y*A - H*B + U*A + 12*Z + 72*c
    assert not restrict_zero(Z**4 - 6*A*Z**2 + 8*B*Z - 3*A**2 + 1728, 3)
    print("K4: four spanning identities and classical quartic passed")

    # x=0 requires polynomial coordinates, as y is then necessarily 2.
    SX, TX = (restrict_zero(polynomial_form(P), 0) for P in (S, T))
    assert SX == {(0, 0, 1, 0): 32, (0, 2, 0, 0): F(32805, 16)}
    assert TX == {(0, 1, 0, 0): F(1, 64)}
    assert restrict_zero(polynomial_form(bracket(S, T)), 0) == h

    # y=0 allows Laurent x powers. V preserves the ideal (y).
    assert all(j >= 0 for P in (S, T) for i, j, k, l in P)
    SY, TY = (restrict_zero(P, 1) for P in (S, T))
    v, b = x**-1, -F(1, 3)*V
    assert bracket(b, v) == h
    naive = -F(35, 192)*v + F(1, 72)*x*b
    assert TY == naive - F(1, 144)*h*x**2
    assert bracket(SY, TY) == h
    assert bracket(TY, v) == F(1, 72)*h*x
    assert SY - 20736*TY**2 == -36*v**2
    assert SY - 20736*naive**2 != -36*v**2
    assert bracket(SY, naive) != h
    print("K5: both components passed, missing h correction rejected")


if __name__ == "__main__":
    check()
