#!/usr/bin/env python3
"""Exact algebra controls for GGV_DYADIC.md (Python 3.12.3, SymPy 1.14.0)."""

from sympy import Poly, diff, expand, symbols

x, a, E, O, N, R, T, DE, DO, DT = symbols("x a E O N R T DE DO DT")


def zero(expr, label, mod2=False):
    expr = expand(expr)
    if expr != 0 and not (mod2 and Poly(expr, *expr.free_symbols, modulus=2).is_zero):
        raise ArithmeticError(label)


def residual(A, u, DA):
    # Equation (5), with n=2N and r=2R, before the parity change.
    return (A*(2*DA - 3*A + 6*u**2 - 6*a*u + 2*N*x)
            - 3*u**4 + 6*a*u**3 - 6*N*x*u**2 - 4*a*R*x**2*u - 4*N*R*x**3)


def identities():
    u = E + O
    P = u*(E - O - 2*a)
    M = (E - a)*DE - (O + a)*DO
    A = P + 2*(N*x + R*x**2 + T)
    DA = diff(A, x)*x + diff(A, E)*DE + diff(A, O)*DO + diff(A, T)*DT
    G = (A*(M+DT) + T*(-3*T + 6*u*O + 3*a*u - 2*R*x**2 - 3*N*x)
         + R**2*x**4 + 2*R*x**2*u*(E + 2*O - a) + 3*N*x*u*O - 3*u**2*O*(O+a))
    zero(residual(A, u, DA) - 4*G, "13")
    b2, b3, t3, t4 = symbols("b2 b3 t3 t4")
    jet = {a: 0, E: b2*x**2, O: b3*x**3, T: t3*x**3+t4*x**4}
    for v, dv in ((E, DE), (O, DO), (T, DT)):
        jet[dv] = x*diff(jet[v], x)
    zero(expand(G.subs(jet)).coeff(x, 4) - (R**2+3*N*t3), "degree four")
    W, H, f, b, g, i2, j1, pi = symbols("W H f b g i2 j1 pi")
    # Linear contribution of DE and the odd polynomial in the first row.
    # R^2 and 2R are tracked separately and do not enter these terms.
    z = symbols("z")
    first = G.subs({T: 0, DT: 0, R: 0, DE: z*i2, O: z*j1, DO: z*j1})
    zero(expand(first).coeff(z, 1) - (E**2*(E+a)*i2 + N*x*E*j1),
         "first row derivative", True)
    form = T**2 + u**2*W + (a*u + N*x)*T + R**2*x**4 + N*x*u*O
    zero(G.subs({DE: 0, DO: O, DT: W}) - form, "16", True)
    even = form.subs(W, 0)
    zero(even.subs(T, O**2) - (O*(O**3 + N*x*E) + a*u*O**2 + R**2*x**4),
         "second row", True)
    zero(a**2*even.subs(T, -N*x*O/a) - (N**2*x**2*O*(O+a) + a**2*R**2*x**4),
         "constant row", True)
    exact = (E-O-2*a)*((E-a)*i2 - (O+a)*j1) - 3*(E-a)*O*(O+a)
    divided = G.subs({DE: 2*i2, DO: 3*O + 2*j1})
    base = divided.subs({T: 0, DT: 0, N: 0, R: 0})
    zero(base - 2*u*exact, "17")
    # Substitute pi^2=2 after separating the base term. DT/2 reduces to W.
    rest = expand((divided-base).subs({a: pi*f, R: pi*b, N: 2*g,
                                        T: pi*H + 2*W, DT: 2*W}))
    reduced = expand(rest.subs(pi**2, 2).subs(pi, 0)/2 + u*exact.subs(a, 0))
    even18 = H**2 + f*E*H + b**2*x**4 + g*x*E*O + u**2*(E*i2+O*j1) + E**2*O**2
    odd18 = u**2*W + f*O*H + g*x*O**2 + E*O**3
    zero(reduced - even18 - odd18, "18", True)
    i0, j3 = symbols("i0 j3")
    split = {E: i0+i2, O: j1+j3}
    lhs = u**2*(E*i2+O*j1) + E**2*O**2
    projection = E**2*j3**2 + E**2*i0*i2 + O**2*i2**2 + O**2*j1*j3
    weight = symbols("weight")
    graded = expand(lhs.subs(split).subs({j1: weight*j1, i2: weight**2*i2,
                                          j3: weight**3*j3}))
    projected = sum(c for (k,), c in Poly(graded, weight).terms() if k % 4 == 2)
    zero(projected - projection.subs(split), "19", True)
    quotient = u**2*(i0*i2 + j1**2) + (i0*E + j1*O)*O**2
    zero((quotient-projection).subs(split), "20", True)
    # A mixed initial form. Test the odd equation too, and reject a wrong lift.
    example = {E: x**4+x**10, O: x**7+x**13, i2: x**10, j1: x**13,
               H: x**14+x**26, W: x**17*(1+x**3)**2, f: 0, b: 0, g: 0}
    zero(even18.subs(example), "mixed even", True)
    zero(odd18.subs(example), "mixed odd", True)
    if Poly(odd18.subs({**example, W: 0}), x, modulus=2).is_zero:
        raise ArithmeticError("missing odd correction accepted")


if __name__ == "__main__":
    identities()
    print("Dyadic identities, low jet, projections and mixed controls passed.")
