#!/usr/bin/env python3
"""Exact regressions for Universal Keller-fibre multiplicity (Python 3, SymPy)."""

import sympy as sp

x, y, z, t, q, P, S, B, C, r, v = sp.symbols("x y z t q P S B C r v")
c = sp.symbols("c0:7")
h = 1 + v * P**2 * (P - 1)


def zero(expr):
    if sp.cancel(expr) != 0:
        raise AssertionError(expr)


def check_family(n, variant, parameter=0):
    # Build H and the source corrections separately.
    base = S + c[2]*P*S**2 + c[3]*P*S**3
    e = {3: sp.Integer(0), **{j: c[j] for j in range(4, n + 1)}}
    if variant == "top":
        H = base + sum(c[j]*(P*S)**j for j in range(4, n + 1))
        H += (h - 1) * H.coeff(S, n) * S**n
        e[n] = c[3]*v*(P - 1) if n == 3 else c[n]*h
    elif variant == "cubic":
        H = base + c[3]*(P**parameter - P**3)*S**3
        e[3] = c[3]*(P**(parameter - 3) - 1)
    else:
        H = base + sum(c[j]*P**(j + parameter)*S**j for j in range(4, n + 1))
        e.update({j: c[j]*P**parameter for j in range(4, n + 1)})

    b = y + 2*c[2]*t*q + 3*c[3]*x*q
    d = x*(5 - 3*t) - c[3]*x**3*z
    for j, ej in e.items():
        b += j*ej.subs(P, t*q)*t**2*x**(j-2)*q**j
        d += (2-j)*ej.subs(P, t*q)*(x*q)**j

    # At t=0, C has nonzero z-slope and B determines y.
    boundary = {t: 0, q: y**2/c[3], x: -1/y}
    zero(b.subs(boundary) + 2*y)
    zero(d.diff(z).subs(boundary) - c[3]/y**3)

    # Work in (x,y,q) with t temporarily independent to keep products sparse.
    # The change from (x,y,z) has determinant t^2.
    d = d.subs(z, (q - y**2*(1+3*t)/c[3])/t**2)
    root = {P: t*q, S: x/t}
    zero(sp.cancel(2*H.subs(root) - b*x**2/t**2 - d).subs(t, 1+x*y))
    zero(sp.cancel(H.diff(S).subs(root) - b*x/t - 1/t).subs(t, 1+x*y))

    def row(f):
        return [f.diff(x) + y*f.diff(t), f.diff(y) + x*f.diff(t), f.diff(q)]

    jac = sp.Matrix([row(f) for f in (t*q, -b/2, d)])
    zero(sp.cancel(t**2 * jac.det(method="berkowitz")).subs(t, 1+x*y) - 1)

    # Full fibre for f(a+S)/g1 with arbitrary normalized coefficients.
    E = H - (B*S**2+C)/2
    zero(E.subs({P: 1, B: 0, C: -2*c[0]})
         - (c[0]+S+sum(c[j]*S**j for j in range(2, n+1))))
    zero(H.subs(P, 0) - S)
    if variant == "top":
        zero(H.expand().coeff(S, n) - c[n]*h*P**(1 if n == 3 else n))

    slope = H.diff(S).subs(S, r)/r
    intercept = 2*H.subs(S, r) - slope*r**2
    point = {S: r, B: slope, C: intercept}
    zero(E.subs(point))
    zero(E.diff(S).subs(point))
    J = r**2*slope.diff(r)
    zero(J + intercept.diff(r))
    if variant == "shift":
        zero(J + 1 - 3*c[3]*P*r**2 - sum(
            j*(j-2)*c[j]*P**(j+parameter)*r**(j-1) for j in range(4, n+1)))


def check_parameters():
    zero(sp.discriminant(h, P) - v**2*(4*v-27))
    zero(h.subs(P, 1) - 1)
    zero(h.expand().coeff(P, 2) + h.expand().coeff(P, 3))
    for n in range(4, 33):
        f = 1 + P**(n-1) - P**2
        zero(sp.gcd(f, f.diff(P)) - 1)
    N, m = sp.symbols("N m")
    vertices = [(0, 0), (4+m, 3), (N+m, N-1), (1, 2)]
    area = sum(a*d-b*c0 for (a, b), (c0, d) in zip(vertices, vertices[1:]+vertices[:1]))
    zero(area - (2*N - 3 + (N-2)*m))


def check_splitting():
    zero(sp.discriminant(S**4+S**3+S, S) + 31)
    H = S + P*S**3 + P**4*S**4
    b = H.diff(S).subs(S, r)/r
    d = 2*H.subs(S, r) - b*r**2
    Q = sp.cancel((H - (b*S**2+d)/2)/(S-r)**2)
    zero(Q - (P**4*S**2+(P+2*P**4*r)*S+P**4*r**2+P*r/2-1/(2*r)))
    disc = sp.discriminant(Q, S)
    zero(disc - (P**2+2*P**5*r+2*P**4/r))
    zero(sp.cancel(r*disc).subs(r, 0) - 2*P**4)

    zero(sp.discriminant(S**5+S**4+S**3+S, S) - 257)
    E = H + P**5*S**5 - (B*S**2+C)/2
    face = sp.cancel(P**5*E.subs(S, S/P**2)).subs(P, 0)
    zero(face - S**3*(1+S**2))


if __name__ == "__main__":
    check_parameters()
    check_splitting()
    print("PASS parameter, area and nonsplitting identities")
    for degree in range(3, 7):
        check_family(degree, "top")
    print("PASS fixed-degree family in ranks 3 through 6")
    for exponent in (4, 7):
        check_family(3, "cubic", exponent)
    for degree, shift in ((4, 0), (5, 1), (6, 3)):
        check_family(degree, "shift", shift)
    print("PASS historical cubic lifts and power shifts in the listed cases")
