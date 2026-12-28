#!/usr/bin/env python3
"""Algebra controls for GGV_FREE_BOUNDARY.md. Python 3.12.3, SymPy 1.14.0."""

from sympy import Poly, diff, expand, symbols

x, a, b, n, r, v, w, t, z = symbols("x a b n r v w t z")
delta = b-a


def zero(expr, label, modulus=None):
    value = expand(expr)
    if value != 0 and not (modulus and Poly(value, *(value.free_symbols or {x}), modulus=modulus).is_zero):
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


def descent():
    """Work over Q(t) with d = 3t^2/4, using independent indices."""
    from sympy import factor, resultant

    t, i, j, l, d0 = symbols("t i j l d")
    d = 3*t**2/4
    alpha = 1/(1+t)

    def beta(i):
        return 6*t/(3*d+i+3*t)

    def gamma(i, j):
        return ((18-6*alpha-6*(beta(i)+beta(j))-(2*d+i+j-3)*beta(i)*beta(j))
                / (2*alpha*(2*d+i+j+3*t)))

    def weight(i):
        return (d-i)/(3*d+i+3*t)

    def cubic(i, j, l):
        return 2*(d+i+j+l-3)*beta(i)*gamma(j, l)+6*beta(i)+12*gamma(j, l)-12

    def identity(expr, label):
        zero(factor(expr), label)

    # A and u perturbations at an arbitrary offset.
    q, B, U, y = symbols("q B U y")
    A = alpha+B*y
    model = equation(A, 1+U*y, 2*d*A-q*B*y, 0, 0, 0).subs(a, 0)
    identity(expand(model).coeff(y, 1)-2*alpha*(4*d-q+3*t)*B-12*(alpha-1)*U,
             "descending pivots")

    # Three labelled monomials. The coefficient of their product sums all
    # six permutations, even when the three indices later specialize equally.
    variables = symbols("z1 z2 z3")
    indices = i, j, l
    linear = symbols("b1:4")
    quad = symbols("c1:4")
    values = {B: alpha}
    A = B
    for m in range(3):
        u, v = (m+1) % 3, (m+2) % 3
        A += linear[m]*variables[m]+2*quad[m]*variables[u]*variables[v]
        values[linear[m]] = beta(indices[m])
        values[quad[m]] = gamma(indices[u], indices[v])
    # Apply D-3 to A^2 by total weight, substituting only after extraction.
    A = Poly(A, *variables)
    u2 = Poly((1+sum(variables))**2, *variables)
    square = A*A
    rest = 6*A*u2-3*u2*u2
    for degree in (1, 2, 3):
        exps = (1,)*degree+(0,)*(3-degree)
        mult = 4*d-sum(d-m for m in indices[:degree])-3
        row = (mult*square.coeff_monomial(exps)+rest.coeff_monomial(exps)).xreplace(values)
        if degree < 3:
            identity(row, "linear and quadratic descent")
        else:
            cyclic = [(i, j, l), (j, l, i), (l, i, j)]
            total = sum(cubic(*p) for p in cyclic)
            identity(row-2*total, "cubic coefficient")
            M = 3*t**2+6*t
            kernel = (6*t**2+10*t+4)*sum(1/(M+2*m+2*r) for _, m, r in cyclic)-1
            identity(total+36*weight(i)*weight(j)*weight(l)*kernel, "weighted square")

    # The same N must annihilate both remaining coefficients in (63).
    z, N = symbols("z N")
    h = (d+1)/3
    g = d-h
    A = alpha+factor(beta(h))*z+factor(gamma(h, h))*z**2+N*z**3
    val = (2*A*(2*d*A-g*z*diff(A, z))-3*(A-(1+z)**2)**2+N*z**3*(A-3*(1+z)**2))
    rows = Poly(val, z)
    P = 6*t**2+9*t+2
    Q = 15*t**2+18*t+2
    n0 = 4*(3*t**2-2)**3*(21*t**2+36*t+16)/(t*P*Q**3)
    residual = (3645*t**7+17388*t**6+35046*t**5+40824*t**4
                + 31464*t**3+16128*t**2+4704*t+512)
    for k in range(3):
        identity(rows.nth(k), "initial sparse coefficients")
    identity(rows.nth(3)-3*t*(N-n0), "linear compatibility")
    identity(rows.nth(4).subs(N, n0)-3*(3*t**2-2)**3*residual/(t*P**2*Q**4),
             "termination residual")
    zero(resultant(3*t**2-4*d0, residual, t)
         + 8957952*(24300*d0**7-64276*d0**6+38991*d0**5+9414*d0**4
                    - 8639*d0**3-2562*d0**2+1827*d0-64), "resultant")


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
    # Retain R=4q with q in the maximal ideal and a,b in 8 times the
    # valuation ring. The 2q term drops only after using the bound on R.
    values.update({a: 8*a, b: 8*b, R: 4*q})
    zero(reduce_at_pi(value-odd(value), 4)
         - (E**3*H+E**2*J*j+2*E**2*df+2*E**2*q*x**2+2*E*H*J**2
            - E*J*p*x-J**4+2*J**3*j), "64 modulo four", 4)
    zero(reduce_at_pi(odd(value), 7)-E**2*g-p*x*J**2-(p*x+E*J)*f-E*J*q*x**2,
         "57 before reduction of R/4", 2)
    zero(E**2*(E*J)+p*x*J**2+(p*x+E*J)*(J**2+E**2)-E*(J**3+p*x*E),
         "solution of 57 under the cubic", 2)
    # A tied reduction at d=80 satisfies both first balance forms. No
    # choice of the two remaining terms can cancel degree 214 in (65).
    Jc = x**27+q*x**19
    V = expand(Jc**3/x)
    fc = Jc**2+V**2
    zero(V**3*(x*diff(V, x)/4)+Jc**4+x*V*Jc, "tied balance", 2)
    zero(V**2*(V*Jc)+x*Jc**2+(x+V*Jc)*fc, "tied odd equation", 2)
    zero(expand(V**2*x*diff(fc, x)/2).coeff(x, 214)-1, "uncancelled coefficient", 2)


if __name__ == "__main__":
    jets()
    descent()
    index_two()
    dyadic()
    print("GGV jets, cubic descent, resultant, parity and lifted balance checks passed.")
