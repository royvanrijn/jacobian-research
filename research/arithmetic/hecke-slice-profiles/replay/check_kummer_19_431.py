"""Finite data for adding 19 to the nonzero Brauer diagonal.

Importing the two-place checker also replays the base calculation.
"""
from math import gcd, lcm

from check_kummer_diagonal_431 import F, H, add, cubic, mod

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

p = 19
m = p*p
# V = u + shift depresses H. All following coefficients are modulo 361.
shift = mod(H[0]/3, m)
a, b = (z % m for z in F[1:])
c = mod(H[1] - H[0]**2/3, m)
e = mod(cubic(H, -H[0]/3), m)
assert F[0] == 0 and (shift, a, b, c, e) == (211, 222, 88, 173, 29)
assert all(mod(cubic(H, u), m) == ((u+shift)**3+c*(u+shift)+e) % m
           for u in range(m))


def pencil(t):
    # At a singular affine point in the algebraic closure, X^2=2 and
    # V^2=12. The two critical values must have equal traces to F_p.
    assert t % p and (a+3*2) % p == (c+3*12) % p == 0
    assert pow(2, 9, p) == pow(12, 9, p) == p-1 and (e-t*t*b) % p
    affine = sum((v**3+c*v+e - t*t*(x**3+a*x+b)) % p == 0
                 for x in range(p) for v in range(p))
    infinity = sum((s**3-t*t) % p == 0 for s in range(p))
    return affine, infinity


def tangent(x, u, t, modulus):
    # Intersect the tangent V = slope X + h with the depressed equation.
    v = u + shift
    assert (v**3+c*v+e - t*t*(x**3+a*x+b)) % modulus == 0
    slope = t*t*(3*x*x+a)*pow(3*v*v+c, -1, modulus) % modulus
    h = (v-slope*x) % modulus
    X = (-3*slope*slope*h*pow(slope**3-t*t, -1, modulus)-2*x) % modulus
    U = (slope*X+h-shift) % modulus
    assert mod(cubic(H, U)-t*t*cubic(F, X), modulus) == 0
    return X, U


def multiples(model, d, P, n):
    # List [1]P,...,[n-1]P modulo p^2. The last sum [n]P is only
    # needed over the field. Check completeness by a separate point count.
    x, y = P
    assert mod(cubic(model, x)-d*y*y, m) == 0
    points = [P]
    while len(points) < n-1:
        points.append(add(points[-1], P, d, model, m))
    residues = [(X % p, Y % p) for X, Y in points]
    assert len(set(residues)) == n-1
    assert add(residues[-1], residues[0], d, model, p) is None
    assert set(residues) == {(X, Y) for X in range(p) for Y in range(p)
                             if mod(cubic(model, X)-d*Y*Y, p) == 0}
    assert all(Y for X, Y in residues)
    return points


def verify():
    first = lcm(32, 4304)*61*8689
    second = 4*lcm(60, 8688)*61*8689
    assert gcd(first, 13*27*21*p) == gcd(second, 17*23*p) == 1
    assert pencil(1) == (18, 3) and pencil(5) == (21, 0)
    assert (1+4*5) % 21 == (-1-2*10) % 21 == 0
    assert all((1+3*j) % p for j in (-1, 1, 5, 10))

    # At infinity V = k X is tangent. Vary t by 19 along that branch.
    def images(t, k):
        assert k % p == 7 and (k**3-t*t) % m == 0
        x = (t*t*b-e)*pow(c*k-t*t*a, -1, m) % m
        point = x, (k*x-shift) % m
        return point, tangent(*point, t, m)

    minus, plus = images(1, 292)
    assert minus == (192, 259) and plus == (74, 7)
    _, moved = images(1+p, 140)
    assert moved == (226, 330)
    assert tuple((v-u) % m for u, v in zip(plus, moved)) == (8*p, 17*p)
    print("Second tangent along infinity: derivative (8, 17).")

    inside = edge = 0
    for d, (x, u), y, n, r, digits in (
            (2, minus, 211, 27, 23, (11, 7)),
            (1, plus, 194, 13, 17, (10, 10))):
        P = multiples(F, d, (x, y), n)
        Q = multiples(H, d, (u, y), r)
        inside += (n-1)*(r-1)//2
        edge += (n+r-2)//2
        if d == 2:
            for i, U, target in [(6, 14, (11, 1)), (18, 3, (7, 7))]:
                # A unit multiple can set the sign on either factor.
                X, Y = (z % p for z in P[i-1])
                assert (X, Y) == ((0, 5) if i == 6 else (6, 1))
                assert (U, 5*Y % p) in {(u0 % p, w % p) for u0, w in Q}
                assert tangent(X, U, 5, p) == target
                assert pow(cubic(F, target[0]), 9, p) == 1

        # [1-n] and [1-r] have the same abscissae as [n-1] and [r-1].
        dx, du = (P[-1][0]-x) % m, (Q[-1][0]-u) % m
        assert dx % p == du % p == 0 and (dx//p, du//p) == digits
        det = digits[0]*digits[1] % p
        assert det
        print(f"d={d}, orders {(n, r)}, last multiples {P[-1]}, {Q[-1]}, "
              f"digits {digits}, determinant {det}")
    assert (inside, edge) == (382, 38)
    assert inside+p-1 == 400 and inside+edge+p+1 == 440
    print("Both smooth pencil counts, tangent moves, reduction groups and CRT tests passed.")


if __name__ == "__main__":
    verify()
