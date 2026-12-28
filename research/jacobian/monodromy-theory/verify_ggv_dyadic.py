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


def transition_checks():
    # Project the Hasse derivative quotient to even powers, clearing V^2.
    i0, i2, j1, j3 = symbols("i0 i2 j1 j3")
    I, J = i0+i2, j1+j3
    V = I+J
    numerator = i0*I+j1*J
    zero(V**2 + (i2+j3)*V + (j3*V+(i2+j3)*J) - numerator, "even quotient", True)
    zero(V**2*(I*i2+J*j1)+I**2*J**2 - (J**4+V**2*(V**2+numerator)),
         "22 squared", True)
    # At a simple root, use a local Taylor polynomial with arbitrary coefficients.
    b, c1, c2, c3, z = symbols("b c1 c2 c3 z")
    v = c1*z+c2*z**2+c3*z**3
    odd = (b+z)*diff(v, z)
    rhs = expand(b*c1**2*(b+z)*(v+odd)*odd).coeff(z, 2)*b**2
    zero(rhs - b**5*c1**3*c2 - b**4*c1**4, "23 simple pole", True)
    # Check the degree-dependent top correction before and after the shift.
    d = symbols("d")
    zero((4*d-3)*(2*z-1)**2+6*(2*z-1)-3
         - 4*((4*d-3)*z**2+(6-4*d)*z+d-3), "odd leading correction")

    # The translated equation divided by (2/c)^2 v0^4.
    c, v0, F, C, X, Fp, Cp = symbols("c v0 F C X Fp Cp")
    H = F**2+2*C/c
    scaled = residual(v0**2*H, v0*F, X*v0**2*(2*F*Fp+2*Cp/c)/c).subs(x, X)
    expected = (X*H*(c*F*Fp+Cp)-3*C*(C+c*a*F/v0)
                +c*N*X*(C-c*F**2)/v0**2 - c**2*R*X**2*(a*F/v0**3+N*X/v0**4))
    zero(scaled*c**2/(4*v0**4)-expected, "translated differential")

    # Shift B by a root of 3*b^2-n*xi*b+nr*xi^3 before reducing (27).
    xi, shift = symbols("xi shift")
    q = 2/c
    H += shift/v0**2
    shifted = residual(v0**2*H, v0*F, X*v0**2*(2*F*Fp+q*Cp)/c).subs({a: 0, x: X})
    at_center = -3*shift**2+2*N*xi*shift-4*N*R*xi**3
    target = (X*H*(c*F*Fp+Cp)-3*C**2+(2*N*X-6*shift)*C/(q*v0**2)
              - 4*N*X*F**2/(q**2*v0**2)
              + (at_center+2*N*(X-xi)*shift-4*N*R*(X**3-xi**3))/(q**2*v0**4))
    zero(shifted/(q**2*v0**4)-target, "shifted differential")

    # The d=12 test is deliberately not a solution of (5).
    lam, eta, alpha = symbols("lam eta alpha")
    u = lam*x**3+x**4+eta*x**12
    even = u-lam*x**3
    t = -4*x**3/3+lam*(x**7+x**14)+(alpha-1)*eta**2*x**24/2
    A = u*(even-lam*x**3)+2*(x+2*x**2+t)
    r = residual(A, u, x*diff(A, x)).subs({a: 0, N: 1, R: 2})
    poly = Poly(r, x)
    for k in range(5):
        zero(poly.nth(k), "test jet")
    zero(3*poly.nth(5)+128, "failed fifth coefficient")
    zero(poly.nth(48)-eta**4*(45*alpha**2+6*alpha-3), "terminal coefficient")
    zero(x**8*x**7+x*(x**7+x**14)-x**8, "first correction", True)
    zero(x**4+x**12-x**4*(1+x)**8, "even jump", True)


def direct_jump_checks():
    # Build the two equations from (5), without using the expression for G.
    Y, Z, DY, DZ = symbols("Y Z DY DZ")
    B = E**2-O**2+2*(Y+R*x**2)
    C = Y-O**2+R*x**2
    DB = 2*E*DE-2*O*DO+2*DY+4*R*x**2
    A = B+2*(N*x+Z)
    G = expand(residual(A, E+O, DB+2*(N*x+DZ)).subs(a, 0)/4)
    other = G.xreplace({v: -v for v in (x, O, DO, Z, DZ)})
    odd = B*DZ+Z*(DB-6*C)+N*x*(DB-3*(Y-O**2)-4*R*x**2)+6*E*O*C
    zero((G-other)/2-odd, "28")
    even = (E**3*DE-3*Y**2-E*O**2*DE+(E**2-O**2)*DY
            + O**3*(DO-3*O)-E**2*O*(DO+3*O)
            + 2*(Y+R*x**2)*(E*DE-O*DO+DY)+2*(N*x+Z)*DZ
            + 6*Y*O**2-2*R*x**2*Y-3*Z**2+6*Z*E*O-3*N*x*Z
            + R**2*x**4+2*R*x**2*(E**2+2*O**2)+3*N*x*E*O)
    zero((G+other)/2-even, "32 even expansion")
    # Keep the linear terms at first contact and separate the R^2 contribution.
    z = symbols("z")
    first = G.xreplace({DE: z*DE, DO: z*O, O: z*O, Y: z*Y, Z: z*Z,
                    DZ: z*Z, DY: 0, R: z*R})
    zero(expand(first).coeff(z, 1)-(E**3*DE+3*N*x*E*O-3*N*x*Z+E**2*Z-3*N*x*Y),
         "30 linearization", True)
    zero(expand(G).coeff(R, 2)-x**4, "30 quadratic parameter")
    # The odd reduction at equality in (33) fails even if the scaled
    # reduction of Y-O^2 is a multiple of V^2.
    V = x**4+x**12
    J = x**9+x**11
    zero(expand((x+V*J)*V**2).coeff(x, 9)-1, "33 order one after division")
    if Poly(J**3, x, modulus=2).rem(Poly(V, x, modulus=2)).is_zero:
        raise ArithmeticError("34 accepted a two-term odd correction")


def transport_checks():
    # Build (38) from the odd part of the unscaled residual. At balance
    # pi^2=2, with DE, DF even derivatives at the indicated scales.
    t, p, q, J, F, Z, e, j, f, z = symbols("t p q J F Z e j f z")
    B = E**2 + t**2*J**2 + 8*F + 2*t**5*q*x**2
    DB = 8*E*e + 2*t**2*J*(J+2*j) + 16*f + 4*t**5*q*x**2
    A = B + 2*(2*t*p*x + 8*t*Z)
    DA = DB + 2*(2*t*p*x + 8*t*(Z+2*z))
    G = expand(residual(A, E+t*J, DA).subs({a: 0, N: 2*t*p, R: t**5*q})/4)
    other = G.xreplace({v: -v for v in (x, J, j, Z, z)})
    odd = expand((G-other)/(16*t))
    # Reduce in the ramified ring before setting its uniformizer to zero.
    lifted = Poly(odd, t, domain="EX").rem(Poly(t**2-2, t, domain="EX")).as_expr()
    if not Poly(lifted).domain.is_ZZ:
        raise ArithmeticError("balance scaling")
    reduced = lifted.subs(t, 0)
    zero(reduced-E**2*Z-p*x*J**2-(p*x+E*J)*F, "38", True)

    # d=80, k=27. Test the order argument with a free higher odd term.
    h = symbols("h")
    V, Jc = x**80, x**27+h*x**29

    def low_part(fc):
        expr = expand(x*Jc**2+(x+V*Jc)*fc)
        return sum(expr.coeff(x, i)*x**i for i in range(163))

    zero(low_part(Jc**2+V**2), "38 low coefficients", True)
    zero(low_part(Jc**2)-x**161, "38 missing top coefficient", True)
    if Poly(low_part(Jc**2), x, h, modulus=2).is_zero:
        raise ArithmeticError("38 accepted a missing top coefficient")

    # The combined endpoint equation, and both surviving pure even choices.
    H, W, g, i2, j1 = symbols("H W g i2 j1")
    V = E+O
    odd = V**2*W + f*O*H + g*x*O**2 + E*O**3
    even = H**2 + f*E*H + g*x*E*O + V**2*(E*i2+O*j1) + E**2*O**2
    combined = H**2 + f*V*H + V*O*(g*x+E*O) + V**2*(E*i2+O*j1+W)
    zero(even+odd-combined, "39", True)
    for value in (0, f*E):
        zero((even+odd).subs({H: value, W: 0, O: 0, i2: 0}), "39 pure even", True)


if __name__ == "__main__":
    identities()
    transition_checks()
    direct_jump_checks()
    transport_checks()
    print("Dyadic identities, transitions, translated differential and controls passed.")
