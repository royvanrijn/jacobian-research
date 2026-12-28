#!/usr/bin/env python3
"""Algebra controls for GGV_FREE_BOUNDARY.md. Python 3.12.3, SymPy 1.14.0."""

from sympy import Poly, diff, expand, symbols

x, a, b, n, r, v, w, t, z = symbols("x a b n r v w t z")
delta = b-a


def zero(expr, label, prime=None):
    value = expand(expr)
    if value != 0 and not (prime and Poly(value, *value.free_symbols, modulus=prime).is_zero):
        raise ArithmeticError(f"{label}: {value}")


def equation(A, u, DA, n, ell, k):
    return (2*A*DA-3*(A-u**2)*(A-u**2+2*a*u)+n*x*(A-3*u**2)
            + 3*ell*x**2*u-3*k*x**3)


def jets():
    A3, m, ell, k = symbols("A3 m ell k")
    u = b+v*x**2+w*x**3
    A = b*(b-2*a)+n*x+r*x**2+A3*x**3
    low = equation(A, u, x*diff(A, x), n, ell, k)
    ell0 = 4*a*delta*v+2*(a-2*b)*r/3
    k0 = n*r/3-2*delta*(b*(2*a*w-A3)-n*v)
    eq = expand(low.subs({ell: ell0, k: k0}))
    for i in range(4):
        zero(eq.coeff(x, i), f"jet {i}")
    # Linear change in A and DA in row m.
    h = symbols("h")
    varied = equation(A+h, u, x*diff(A, x)+m*h, n, ell, k)
    zero(diff(varied, h).subs({x: 0, h: 0})-2*b*((b-2*a)*m+3*a), "recursion")
    # Scaled characteristic-three projection in class one, using DH=H1-H2.
    H0, H1, H2, q = symbols("H0 H1 H2 q")
    prod = expand((H0+q*H1+q**2*H2)*(q*H1-q**2*H2))
    zero(prod.coeff(q, 1)+prod.coeff(q, 4)-H0*H1+H2**2, "class one", 3)
    zero((1+q+q**2)*(1-q)-(1-q)**3, "simple root test", 3)
    # Exact family on the boundary of (43). Substitute A=alpha*u^2.
    alpha, D, U = symbols("alpha D U")
    generic = equation(alpha*U**2, U, 2*alpha*U*D, 0, 0, 0)
    zero(generic.subs(a, (1-alpha)*b/2)
         - U**3*(4*alpha**2*D-3*(alpha-1)**2*(U-b)), "homogeneous family")
    zero(ell0.subs({a: (1-alpha)*b/2, v: 1, r: 2*alpha*b})
         - b**2*(3*(alpha-1)**2-8*alpha**2)/3, "degree two residue")


def index_two():
    y = symbols("y")
    P = (x*y**3+(4*x**3+14)*y**2+(16*x**5/3+32*x**2)*y
         + 64*x**7/21+16*x**4-192*x)
    Q = x*y**2+(2*x**3+6)*y+8*x**5/5
    zero(diff(P, x)*diff(Q, y)-diff(P, y)*diff(Q, x)+x*y**4+22*y**3+1152, "Jacobian")
    u = Q.coeff(y, 1)/2
    A = expand(x*P.coeff(y, 1)-2*u*P.coeff(y, 2)+3*u**2)
    zero(u-3-x**3, "u")
    zero(A+57+2*x**3-x**6/3, "A")
    zero(equation(A, u, x*diff(A, x), 0, 0, 1152).subs(a, 11), "pair")
    T = expand((A-u*(3-x**3-22))/2)
    zero(T.coeff(x, 3)-10, "Z3")
    zero(-2*(3-11)*3*(2*11-A.coeff(x, 3))-1152, "constant")
    zero(3*(3-11)*3*T.coeff(x, 3)+720, "nonzero third-row correction")


def dyadic():
    E, O, Y, Z, N, R = symbols("E O Y Z N R")
    DE, DO, DY, DZ = symbols("DE DO DY DZ")
    u, T, DT = E+O, Y+Z, DY+DZ
    A = u*(E-O-2*a)+2*(N*x+R*x**2+T)
    DA = x*diff(A, x)+sum(diff(A, i)*di for i, di in
                         zip((E, O, Y, Z), (DE, DO, DY, DZ)))
    # Start directly from (40) and (41).
    ell = 4*a*delta*v+4*(a-2*b)*(R+delta*v)/3
    k = 4*N*(R+delta*v)/3-2*delta*(b*(4*a*w-2*z)-2*N*v)
    value = expand(equation(A, u, DA, 2*N, ell, k)/4)
    M = E*DE-O*DO
    Ga = (A*(M-a*(DE+DO)+DT)+T*(-3*T+6*u*O+3*a*u-2*R*x**2-3*N*x)
          + R**2*x**4+2*R*x**2*u*(E+2*O-a)+3*N*x*u*O-3*u**2*O*(O+a))
    change = 2*delta*((2*a-b)*v-R)*x**2*u-delta*(4*N*v+3*b*(z-2*a*w))*x**3
    psi = (-2*a*u*(M+DT)-a*A*(DE+DO)+3*a*u*T-2*a*R*x**2*u-3*a*u**2*O+change)
    zero(value-Ga-change, "45")
    zero(value-Ga.subs(a, 0)-psi, "total correction")

    def odd(f):
        return expand((f-f.xreplace({i: -i for i in (O, DO, Z, DZ, x)}))/2)

    B = E**2-O**2+2*(Y+R*x**2)
    DB = 2*(M+DY)+4*R*x**2
    F, DF = Y-O**2, DY-2*O*DO
    expected = (B*DZ+Z*(DB-6*(F+R*x**2))+N*x*(2*E*DE+2*O*DO+2*DF-3*F)
                + 6*E*O*(F+R*x**2)+odd(psi))
    zero(odd(value)-expected, "46")
    y = symbols("y")
    low = {E: b+v*x**2+t*x**4, O: w*x**3, Y: y*x**4, Z: z*x**3}
    for i, di in zip((E, O, Y, Z), (DE, DO, DY, DZ)):
        low[di] = x*diff(low[i], x)
    row = (R**2+3*N*z+3*N*(b-2*a)*w+(6*b-4*a)*R*v+4*b*(2*a**2-3*a*b+b**2)*t
           + (4*b**2-6*a*b)*v**2+(4*b**2-5*a*b)*y)
    zero(expand(value.subs(low)).coeff(x, 4)-row, "46a")

    # Work in Z[pi], pi^2=2, keeping arbitrary small boundary coefficients.
    pi, p, q, J, j, H, f, df, g, dg = symbols("pi p q J j H f df g dg")
    values = {DE: 4*H, O: pi*J, DO: pi*(3*J+2*j), Y: 2*J**2+4*f,
              DY: 4*J*(3*J+2*j)+8*df, Z: 8*pi*g, DZ: 8*pi*(g+2*dg),
              N: 2*pi*p, R: 4*pi*q, a: 8*pi*a, b: 8*pi*b, w: pi*w, z: 8*pi*z}

    def reduce_at_pi(poly, power):
        # Reduce before division. Multiplying by pi/2 divides by pi.
        scaled = expand(poly.xreplace(values)*(pi/2)**power)
        result = Poly(scaled, pi, domain="EX").rem(Poly(pi**2-2, pi, domain="EX")).as_expr()
        if not Poly(result).domain.is_ZZ:
            raise ArithmeticError("nonintegral balance form")
        return result.subs(pi, 0)

    zero(reduce_at_pi(value-odd(value), 4)-E**3*H-J**4-E**2*J*j-p*x*E*J, "56", 2)
    zero(reduce_at_pi(odd(value), 7)-E**2*g-p*x*J**2-(p*x+E*J)*f, "57", 2)
    # An added odd term passes the low part of (57) but fails class zero of (56).
    V, Jc = x**80, x**27+q*x**29
    fc = Jc**2+V**2
    trial = expand(x*Jc**2+(x+V*Jc)*fc)
    zero(sum(trial.coeff(x, i)*x**i for i in range(163)), "low part of 57", 2)
    zero(Jc**4+x*V*x**27-q**4*x**116, "higher odd obstruction", 2)


if __name__ == "__main__":
    jets()
    index_two()
    dyadic()
    print("Free boundary jets, index two, projections, parity and balance controls passed.")
