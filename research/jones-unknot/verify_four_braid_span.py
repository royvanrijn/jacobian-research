"""Finite coefficient sieve and exact isometry controls at Laurent spans 5 and 6."""

from itertools import product

import sympy as sp

if not __debug__:
    raise SystemExit("Assertions are required.")

t = sp.Symbol("t")
c = t+1/t
phi = t**2-t+1
Y = sp.diag(-t, 1)
Z = sp.Matrix([[1-c, -c*(t-1)], [1-1/t, c-1]])
E = sp.diag(1, -1)


def reverse(f):
    return sp.expand(t**sp.degree(f, t)*f.subs(t, 1/t))


def norm(f):
    return sp.expand(f*f.subs(t, 1/t))


def at_quarter(h, j):
    # For c=j/4 use p[n]=4^n(t^n+t^-n). The score is 4^5 H Hbar.
    p = [2, j]
    for _ in range(2, 6):
        p.append(j*p[-1]-16*p[-2])
    score = 4**5*sum(a*a for a in h)
    for n in range(1, 6):
        score += 4**(5-n)*p[n]*sum(a*b for a, b in zip(h, h[n:]))
    return j*(8-j)*score <= 16*4**5


def sieve():
    residues = [(0, 0, 0)]
    residues += [tuple(s*int(i == j) for i in range(3)) for j in range(3) for s in (-1, 1)]
    survivors = set()
    for k in product(range(-6, 7), range(-5, 6), range(-6, 7)):
        k0, k1, k2 = k
        if abs(k0-k2) > 2 or abs(k0+k2) > 10:
            continue
        if k2 < 0 or (k2 == 0 and k1 <= 0):
            continue
        for r in residues:
            h = tuple(a+b for a, b in zip(k, r, strict=True))+k
            if h[0] and all(at_quarter(h, j) for j in range(1, 8)):
                survivors.add(sum(a*t**i for i, a in enumerate(h)))
    return survivors


def associate(f):
    """Polynomial with nonzero constant and positive leading coefficient."""
    g = sp.cancel(f).expand()
    order = min(int(term.as_coeff_exponent(t)[1]) for term in g.as_ordered_terms())
    h = sp.Poly(sp.expand(t**(-order)*g), t, domain=sp.ZZ)
    return sp.sign(h.LC())*h.as_expr()


def check():
    H2 = sp.expand((t-1)*(t**3+1))
    H3 = sp.expand(phi*(t**3+1))
    P = 2*t**5-2*t**4+t**3+2*t**2-2*t+2
    Q = t**5-t**4+t**2-t+1
    assert sieve() == {H2, H3, P, reverse(P), Q, reverse(Q)}
    # Modulo two the reciprocal prime t²+t+1 occurs to odd order.
    prime = sp.Poly(phi, t, modulus=2)
    assert prime.is_irreducible
    for h in (Q, reverse(Q)):
        n = sp.Poly(sp.expand(t**7*(1-c*(2-c)*norm(h))), t, modulus=2)
        assert (n % prime**3).is_zero and not (n % prime**4).is_zero
    A2 = t**6-2*t**5+2*t**4-t**2+2*t-1
    A3 = t**7-2*t**6+3*t**5-t**4-t**3+2*t**2-2*t+1
    D = 2*t**5-2*t**4+t**2-2*t+2
    for f in (A2, A3, D):
        assert sp.Poly(f, t).is_primitive
        g = sp.Poly(f, t, modulus=3)
        assert g.degree() == sp.degree(f, t) and g.is_irreducible
        assert f != reverse(f) and f != -reverse(f)
    for h, f in ((H2, A2), (H3, A3), (P, phi*D), (reverse(P), phi*D)):
        assert sp.expand(norm(f)+c*(2-c)*norm(h)) == 1

    def first_column(R, f, h, value):
        assert R.subs(t, -1) == value
        assert associate(R[0, 0]) == associate(f)
        assert associate(R[1, 0]/(t-1)) == h

    for s in (-1, 1):
        for j, h, f in ((2, H2, A2), (3, H3, A3)):
            R = Z*Y**(s*j)*Z
            for M in (R, E*R*E):
                first_column(M, f if s == 1 else reverse(f), h, sp.eye(2))
        F = E*Z*Y**s*Z*E
        d = phi*(D if s == -1 else reverse(D))
        reflection = -Z.subs(t, -1)
        first_column(-Z*F, d, P if s == -1 else reverse(P), reflection)
        first_column(-F*Z, d, reverse(P) if s == -1 else P, reflection)
    print("Six residual polynomials, two norm exclusions and twelve representatives passed")


if __name__ == "__main__":
    check()
