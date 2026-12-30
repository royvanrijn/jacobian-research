"""Exact controls for the folded lift and discrete mirror obstructions."""

from functools import cache

import sympy as sp

from verify_four_braid_bands import A, B, C, I, equal, t

if not __debug__:
    raise SystemExit("Assertions are required.")

q = I[:, 1]
G = sp.Matrix([[1+t, -1, 0], [-t, 1+t, -1], [0, -t, 1+t]])
L = A*B**4*C*B**-4
S = sp.Matrix.hstack(q, sp.ones(3, 1), sp.Matrix([t, t-1, -1]))
c = t+1/t
Y = sp.diag(-t, 1)
Z = sp.Matrix([[1-c, -c*(t-1)], [1-1/t, c-1]])
E = sp.diag(1, -1)
F = E*Z*Y*Z*E
x = C*A.inv()
V = x.inv()*B*x
delta = (A*C*B)**2


def clean(m):
    return m.applyfunc(sp.cancel)


def remainder(f, modulus):
    num, den = sp.fraction(sp.cancel(f))
    return sp.rem(num*sp.invert(den, modulus, t), modulus, t)


def check_lifts():
    equal(B*S, S*sp.diag(-t, 1, 1))
    equal(V*S, S*sp.diag(1, Y))
    equal(delta*S, t**2*S*sp.diag(-1, Z))
    equal(Z*Z, sp.eye(2))
    U = clean(S*sp.diag(1, F)*S.inv())
    projection = sp.Matrix([[1, 0, -1], [0, 1, 0]])
    a, b = A[:2, :2], B[:2, :2]
    n = clean(a*b**4*a*b**-4)
    for m, j in ((V, 1), (B, 1), (U, 49)):
        equal(projection*m.subs(t, -1), b.subs(t, -1)**j*projection)
    equal(U.subs(t, -1), sp.Matrix([[-34, 0, 35], [-49, 1, 49], [-35, 0, 36]]))
    assert sp.cancel(n[0, 1]-(t-1)/t**2) == 0
    equal(n.subs(t, -1), sp.Matrix([[-11, -2], [-16, -3]]))
    equal(B.subs(t, -1)**-14*V.subs(t, -1)**-35*U.subs(t, -1), I)
    equal((a*b)**3, t**3*sp.eye(2))
    equal((a*a*b)**2, t**3*sp.eye(2))
    model = (-t)**14*B**-14*V**-35*U
    equal(model*S, S*sp.diag(1, (-t)**14*Y**-35*F))
    for order in (10, 18):
        modulus = sp.cyclotomic_poly(order, -t)
        assert remainder((-t)**(order//2)+1, modulus) == 0
        assert remainder(n[0, 1], modulus) != 0
        for g in (a, b):
            assert all(remainder(f, modulus) == 0 for f in g**order-sp.eye(2))
        lift = V**(order//2)*delta*V*delta.inv()*V**(-order//2)
        assert all(remainder(f, modulus) == 0 for f in lift-U)
        # In the fold the example conjugates by B^(-14-35+1).
        r = (-14-35+1) % order
        assert r not in (0, order//2)
        assert any(remainder(f, modulus) != 0 for f in b**r*n-n*b**r)
    print("Plane lifts, specialization at -1, and folded obstructions at orders 10 and 18 passed")


# Word, coordinate (one-based), and (k, j, a, b, c) for d = a - b X - c X^2.
# Capital letters denote the generators, lowercase their inverses.
WITNESSES = (
    ("BCaCBaaaBC", 1, (
        (1, 0, 13, 1, 5), (1, 1, 30, 3, 11), (1, 2, 30, 3, 11),
        (1, 3, 13, 1, 5), (1, 4, 7, 0, 3), (1, 8, 7, 0, 3))),
    ("CCCCba", 2, ((1, 5, 2, 0, 1),)),
    ("BBBCabbbabbaCBaaaBC", 1, (
        (2, 0, 60, 7, 21), (2, 1, 94, 11, 33), (2, 2, 60, 7, 21))),
    ("BCabbbaCBaaaBC", 1, ((2, 5, 88, 10, 31),)),
    ("BCabbaaCBaaaBC", 1, ((2, 6, 126, 15, 44), (3, 4, 56, 6, 20))),
    ("baCCBBCabbaabbaCBaaaBC", 3, ((3, 0, 321, 38, 112), (3, 1, 436, 52, 152))),
    ("bbaabAAbbaabCbaabbaabCCCCba", 3, ((3, 5, 445, 53, 155), (3, 6, 402, 48, 140))),
    ("BccaBCabbaabbaCBaaaBC", 1, (
        (4, 0, 30, 3, 11), (4, 1, 30, 3, 11), (4, 2, 13, 1, 5),
        (4, 3, 7, 0, 3), (4, 7, 7, 0, 3), (4, 8, 13, 1, 5))),
    ("bAAbaabbaabCCCCba", 3, ((4, 6, 2, 0, 1),)),
)


def check_mirrors():
    # The inverse supplies j+2. Reversal and conjugation interchange signs.
    J = I[::-1, :]
    D = sp.diag(1, -1/t)
    equal(L.inv()*q, B**5*V**2*L*q/t)
    equal(J*S.subs(t, 1/t), S*sp.diag(1, D))
    equal(J*L.subs(t, 1/t)*q, t**3*B*V**2*L*q)
    for g, h in zip((A, B, C), (C, B, A), strict=True):
        equal(J*g.subs(t, 1/t)*J, h.inv())
    for g, h in ((Z, Z), (Y, Y.inv()), (E, E), (F, F.inv())):
        equal(D*g.subs(t, 1/t), h*D)

    modulus = sp.cyclotomic_poly(18, t)
    X = -t-1/t
    assert remainder(X**3-3*X+1, modulus) == 0
    assert remainder((-t)**9-1, modulus) == 0
    lo, hi = sp.Rational(153208, 100000), sp.Rational(153209, 100000)
    assert 1 < lo < hi < 2 and lo**3-3*lo+1 < 0 < hi**3-3*hi+1
    assert sp.Rational(347, 1000) < lo**2-2 < hi**2-2 < sp.Rational(348, 1000)

    @cache
    def point(k, j):
        return clean(S*sp.diag(1, F**k*Y**j)*S.inv()*L*q)

    letters = dict(A=A, B=B, C=C, a=A.inv(), b=B.inv(), c=C.inv())
    covered = set()
    for word, i, rows in WITNESSES:
        row = G[i-1, :]
        for letter in word:
            row = (row*letters[letter]).applyfunc(lambda f: remainder(f, modulus))
        for k, j, a, b, c2 in rows:
            # Since G=(1+t)H, the numerator norm removes the denominator 2-X.
            eta = remainder((row*point(k, j))[0], modulus)
            d = eta*eta.subs(t, 1/t)-(2-X)
            assert remainder(d-(a-b*X-c2*X**2), modulus) == 0
            assert b >= 0 and c2 > 0
            assert a-b*lo-c2*lo**2 < 0 < a-b*(hi**2-2)-c2*(hi**2-2)**2
            for index in (j, j-2):
                covered.add((k, index % 9))
                covered.add((-k % 9, -index % 9))
    assert covered == {(k, j) for k in range(1, 9) for j in range(9)}
    print(f"{len(WITNESSES)} mirror words, rational signs and all {len(covered)} ordered residues passed")


if __name__ == "__main__":
    check_lifts()
    check_mirrors()
