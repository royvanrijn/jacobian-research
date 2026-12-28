#!/usr/bin/env python3
"""Check the differential identity and the finite GGV exclusions in GGV_DIFFERENTIAL.md.

Python 3.12.3, SymPy 1.14.0, Singular 4.3.2. The argument for all multiples
of three is written, independent of this checker.
"""

from math import isqrt
from pathlib import Path
import sys

from sympy import Poly, Rational, binomial, diff, expand, groebner, isprime, resultant, symbols

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from singular_runner import run_singular  # noqa: E402

x, a, n, r = symbols("x a n r")


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def residual(A, u):
    """The constant coefficient equation after eliminating K and the low jets."""
    K3 = 3*A - 2*x*diff(A, x) - n*x - 6*u**2 + 6*a*u
    F3 = 3*u**4 - 6*a*u**3 + 3*n*x*u**2 + 2*a*r*x**2*u + n*r*x**3
    return expand(-F3 - A*K3)


def controls():
    w, D, A, E, K, u, l, k, dD, dA, dE = symbols("w D A E K u l k dD dA dE")
    H = w**3 + D*w**2 + A*w + E
    # Multiply the fibre equation by 2*x^3*w and move the prescribed terms left.
    equation = (2*w*(dD*w**2 + dA*w + dE - 2*H) + (w**2 + K)*diff(H, w)
                + (w-u)**4 + 2*a*(w-u)**3 + n*x*(w-u)**2 + l*x**2*(w-u) + k*x**3)
    F = u**4 - 2*a*u**3 + n*x*u**2 - l*x**2*u + k*x**3
    expected = [
        A*K + F, 2*D*K + 2*dE - 4*E - 4*u**3 + 6*a*u**2 - 2*n*x*u + l*x**2,
        3*K + 2*dA - 3*A + 6*u**2 - 6*a*u + n*x, 2*dD - 2*D - 4*u + 2*a,
    ]
    require(Poly(equation, w).all_coeffs() == list(reversed(expected)), "involution")
    b2, b3, v3 = symbols("b2 b3 v3")
    low = a + b2*x**2 + b3*x**3
    jet = -a**2 + n*x + r*x**2 + v3*x**3
    Kjet = jet - (2*x*diff(jet, x) + n*x)/3 - 2*low**2 + 2*a*low
    odd = expand(jet*Kjet + F.subs(u, low))
    even = expand(expected[1].subs({K: Kjet, D: -a + 2*b2*x**2, u: low, dE: 2*E}))
    require(expand(even.coeff(x, 2) - l - 2*a*r/3) == 0, "resonance")
    require(expand(odd.coeff(x, 3) - k + n*r/3) == 0, "constant term")
    require(expand(residual(jet, low) + 3*odd.subs({l: -2*a*r/3, k: n*r/3})) == 0,
            "elimination")
    # Section 3.5 of arXiv:1310.8249v3 after exchange of variables.
    example = residual(-(a + x**3/2)**2, a + x**3/2).subs({n: 0, r: 0})
    require(example == 0, "zero-constant family")
    require(residual(-a**2+n*x+r*x**2, a).coeff(x, 4) == r**2, "failed jet")


def ruled_control():
    """Relax the two boundary equalities at j=2, keeping the full segment."""
    y, Y, s = symbols("y Y s")
    P = (x*y**3 + (4*x**3+14)*y**2 + (16*x**5/3+32*x**2)*y
         + 64*x**7/21 + 16*x**4 - 192*x)
    Q = x*y**2 + (2*x**3+6)*y + 8*x**5/5
    J = expand(diff(P, x)*diff(Q, y)-diff(P, y)*diff(Q, x))
    require(J == -x*y**4-22*y**3-1152, "relaxed determinant")
    require((P.coeff(y, 2).subs(x, 0), Q.coeff(y).subs(x, 0)) == (14, 6),
            "boundary coefficients")
    faces = []
    for F, degree, height in ((P, 7, 3), (Q, 5, 2)):
        poly = Poly(F.subs(y, Y*x**2), x)
        require(poly.degree() == degree and Poly(F, y).degree() == height
                and F.coeff(y, height) == x, "ruled support")
        faces.append(poly.LC())
    require(resultant(*faces, Y) == Rational(1024, 18375), "coprime faces")
    local = expand(s**9 * J.subs({x: 1/s, y: Y/s**2}))
    require(local == -Y**4-22*s**3*Y**3-1152*s**9, "Newton segment")
    require(expand(J+1152+y**3*(x*y+22)) == 0, "triple component")


def relaxed_rows():
    b, v, w, t, l, k = symbols("b v w t l k")
    u = b+v*x**2+w*x**3
    A = b*(b-2*a)+n*x+r*x**2+t*x**3
    D = a-2*b+2*v*x**2+w*x**3
    K = expand(A-(2*x*diff(A, x)+n*x)/3-2*u**2+2*a*u)
    invariant = expand(4*u**3-6*a*u**2+2*n*x*u-l*x**2-2*D*K)
    product = expand(A*K+u**4-2*a*u**3+n*x*u**2-l*x**2*u+k*x**3)
    ell = 4*a*(b-a)*v+2*(a-2*b)*r/3
    const = n*r/3+2*(a-b)*(b*(2*a*w-t)-n*v)
    require(expand(invariant.coeff(x, 2)-ell+l) == 0, "relaxed invariant")
    require(expand(product.subs(l, ell)).as_poly(x).nth(3).expand() == expand(k-const),
            "relaxed product")
    require(expand(product.subs(l, ell)).as_poly(x).nth(2) == 0, "quadratic compatibility")
    # Triple (or higher) at j=2. No division by a, b or a-2b.
    h, i = symbols("h i")
    for alpha in (-1, Rational(1, 3)):
        for value in (0, 1):
            jet = A.subs(n, 0)+h*x**4+i*x**5+alpha*x**6
            f = u.subs({w: 1, v: value})
            poly = Poly(2*x*jet*diff(jet, x)-3*(jet-f**2)*(jet-f**2+2*a*f), x)
            require(poly.degree() <= 11, "top")
            sub = {}
            for row, var in zip(range(11, 7, -1), (i, h, t, r)):
                p = Poly(poly.nth(row).subs(sub), var)
                require(p.degree() == 1 and p.LC().is_Rational and p.LC() != 0, "pivot")
                sub[var] = -p.nth(0)/p.LC()
            rows = [expand(poly.nth(j).subs(sub)) for j in (7, 6, 5, 4)]
            if value:
                require(list(groebner(rows, a, b, domain="QQ")) == [1], "nonzero quadratic")
            else:
                target = b*(b-a) if alpha == -1 else (3*a-b)*(3*a-11*b)
                require(Poly(rows[1], a, b).monic() == Poly(target, a, b, domain="QQ").monic(),
                        "sixth coefficient")
                third = poly.nth(3).subs(sub)
                require(expand(third).as_poly(a, b).rem(Poly(target if alpha == -1 else 3*a-b,
                                                              a, b, domain="QQ")).is_zero,
                        "zero constant branches")
                if alpha != -1:
                    require(third.subs({a: 11, b: 3}) == 3*1152, "triple branch")


def scalar_controls():
    # Compute (S) directly on the relaxed example. At nonintegral weights
    # reduce the numerator over the common denominator q0^(alpha+i).
    s, Y = symbols("s Y")
    q0 = Y**2+2*Y+Rational(8, 5)
    R = Y**4+22*s**3*Y**3+1152*s**9
    for i in range(10):
        alpha = 1+Rational(7-i, 5)
        num = expand(sum(binomial(-alpha, h)*(6*Y)**h*q0**(i-h)*R.coeff(s, i-3*h)
                         for h in range(i//3+1)))
        if alpha.is_integer:
            require(i in (2, 7) and num == 0, "integral weights")
            continue
        def scalar(f):
            p = Poly(f, Y)
            while p.degree() > 0:
                h = p.degree()-1
                term = Y**h*p.LC()/(h+2-2*(alpha+i))
                p -= Poly(q0*diff(term, Y)+(1-alpha-i)*diff(q0, Y)*term, Y)
            return p.nth(0)
        require(scalar(num) == 0, "vanishing period")
        if i == 9:
            require(scalar(num+q0**i) != 0, "changed constant")


def test(j, prime, alpha, length):
    """For an irreducible leading equation one prime of its quadratic field suffices."""
    d = j + 1
    if prime:
        require(isprime(prime) and prime > 4*d and (4*d-3) % prime, "prime")
        require(isqrt(12*d)**2 != 12*d, "both rational branches must be tested separately")
        require(((4*d-3)*alpha**2+6*alpha-3) % prime == 0, "leading root")
    else:
        require(d == 3 and alpha in (-1, Rational(1, 3)), "rational control")

    def layer(name, degree):
        return [(degree-i, symbols(f"{name}{i}")) for i in range(3 if name == "v" else 2, degree)]

    vterms, bterms = layer("v", 2*d), layer("b", d)
    A = -a**2 + n*x + r*x**2 + sum(v*x**(2*d-w) for w, v in vterms) + alpha*x**(2*d)
    u = a + sum(b*x**(d-w) for w, b in bterms) + x**d
    ring = vterms + bterms + [(d, a), (2*d-1, n), (2*d-2, r)]
    ring.sort(key=lambda pair: (pair[0], str(pair[1])), reverse=True)
    weights, variables = zip(*ring)
    rows = []
    for (i,), coeff in Poly(residual(A, u), x).terms():
        poly = Poly(coeff, *variables, **({"modulus": prime} if prime else {}))
        if poly.is_zero:
            continue
        require(all(sum(w*e for w, e in zip(weights, mon)) == 4*d-i
                    for mon in poly.monoms()), "weight")
        rows.append(str(poly.clear_denoms()[1].as_expr()).replace("**", "^"))
    require(len(rows) == 4*d-4, "coefficient count")
    names = ",".join(map(str, variables))
    grading = ",".join(map(str, weights))
    lines = [f"ring S={prime},({names}),wp({grading});",
             "ideal I=" + ",\n".join(rows) + ";", "option(redTail);", "ideal G=std(I);"]
    if prime:
        lines.append(f'if (dim(G)==0 && vdim(G)=={length}) {{ print("FINITE"); }}')
    else:
        lines.append(f'if (dim(G)=={length} && reduce(n*r,G)==0) {{ print("FINITE"); }}')
    run_singular("\n".join(lines), timeout=900, required_markers=("FINITE",))
    print(j, prime, alpha, length if prime else "n*r in ideal", flush=True)


if __name__ == "__main__":
    controls()
    ruled_control()
    relaxed_rows()
    scalar_controls()
    for case in [(1, 31991, 14430, 2), (2, 0, -1, 1), (2, 0, Rational(1, 3), 0), (3, 32003, 9769, 66),
                 (4, 31991, 11150, 338), (5, 31991, 11872, 1709), (6, 32003, 14569, 8621),
                 (7, 31991, 20396, 43133)]:
        test(*case)
