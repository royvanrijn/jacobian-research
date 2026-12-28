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


def differential_descent():
    """Formal jets in z=1/V. The certificate uses only the first two powers."""
    from sympy import Matrix, cancel
    from sympy.polys.matrices import DomainMatrix

    d = 3*t**2/4
    c = 3*t*(t+2)/2
    h = 3*(3*t+2)*(t+1)-c
    H = 3*t*(t+1)
    e = 6*(t+1)**2
    V, W, R, F, ell, k = symbols("V W R F ell k")
    M = (2*n*x-3*a**2)/4
    L = (a**3-a*n*x+ell*x**2)/4
    K = (3*a**4-4*a**2*n*x+2*a*ell*x**2+n**2*x**2-4*k*x**3)/16
    B = ((h+c)/3-c)*M-x*diff(M, x)
    A = (V**2+R+M)/(t+1)
    u = V+W+a/2
    DA = (2*V*(d*V+H*W)+(h+c)*W**2-c*R+B+e*F+x*diff(M, x))/(t+1)
    P = W**3-W*R-L
    Q = R**2/4-3*R*W**2/2+W**4/4-M*W**2-L*W-K
    zero(cancel(equation(A, u, DA, n, ell, k)
                - 12*(V*(V*F-P)-Q+(R+M)*F)), "quadratic in V")

    # Drop M,L,K for the largest weights. Keep the two z coefficients
    # as a pair so that differentiating a jet never requires division.
    W1, W2, W3 = symbols("W1 W2 W3")
    jets = W, W1, W2, W3
    P, Q = (p.subs({a: 0, n: 0, ell: 0, k: 0}) for p in (P, Q))

    def D0(p):
        return (sum(diff(p, i)*j for i, j in zip(jets, jets[1:]))
                + diff(p, R)*((h+c)*W**2-c*R))

    def advance(pair):
        p, q = pair
        return (expand(D0(p)-d*p),
                expand(D0(q)-2*d*q+e*P*diff(p, R)-H*W*p))

    f, y = [(P, Q)], [(Q, -R*P)]
    for _ in range(3):
        f.append(advance(f[-1]))
        y.append(advance(y[-1]))

    def G(ff, yy):
        p, q, r = ff[:3]
        dp, ddp = q+d*p, r+2*d*q+d**2*p
        T = (4*W2*p+3*W1*dp-W*ddp
             + (4*c-9*h/2)*W1*p-(4*c+5*h/2)*W*dp
             + (h**2-4*c*(h+c))*W*p)
        return yy[2]+2*(d+c-h)*yy[1]+(d-2*h)*(d+2*c)*yy[0]-T

    G1, G2 = (G([i[j] for i in f], [i[j] for i in y]) for j in (0, 1))
    zero(G1, "G first power")
    m, s, q = symbols("m s q")
    lead = {W: 1, W1: m, W2: m**2, W3: m**3, R: (c+h)/(c+2*m)}
    divisor = 27*(t+1)/(16*(4*m+3*t**2+6*t)**2)
    cubic = cancel(G2.subs(lead)/divisor)
    if Poly(cubic, m, t).degree_list() != (3, 7):
        raise ArithmeticError("unexpected obstruction degrees")

    def signs(p, expected, *variables):
        poly = Poly(p, *variables)
        if expected*poly.TC() <= 0 or any(expected*i <= 0 for i in poly.coeffs()):
            raise ArithmeticError("failed coefficient sign check")

    shifted = cubic.subs(m, d*(2-q)/5)
    signs(shifted, 1, t, q)
    signs(shifted.subs(t, -3-s), -1, s, q)

    near = cubic.subs(m, (3*t**2+2)/10)
    signs(near.subs(t, s+3), 1, s)
    signs(near.subs(t, -3-s), -1, s)

    # At zero the linear jets W_1 and V_1 vanish. G[1] is linear in n.
    V0 = H*(b-a/2)/(H-d)
    W0 = b-a/2-V0
    M0 = M.subs(x, 0)
    R0 = (1+t)*b*(b-2*a)-V0**2-M0
    f0 = (c*R0-(h+c)*W0**2-B.subs(x, 0))/e
    y0 = V0*f0-W0**3+W0*R0+a**3/4
    R1 = (1+t)*n-n/2
    f1 = ((1+c)*R1-expand(B).coeff(x, 1))/e
    y1 = V0*f1+W0*R1-a*n/4
    low = {W: W0, W1: 0, W2: 0}
    linear = cancel(G([f1]*3, [y1]*3).subs(low))
    polynomial = 135*t**6-1314*t**5-8880*t**4-17856*t**3-15808*t**2-6112*t-704
    zero(cancel(linear.subs(b, a)+a*n*polynomial/(64*(3*t+4))), "strict linear jet")
    zero(cancel(linear.subs(n, 0)), "linear jet with n zero")
    signs(polynomial.subs(t, -3-s), 1, s)

    # The pure quintic and the first mixed power, before specializing W.
    left, right = kernels(t, m, q)

    def weighted(operator, expr):
        return operator.subs(q, 0)*expr+diff(operator, q)*(5*m*expr-D0(expr))

    zero(G2-weighted(left, W**5)-weighted(right, W*(R-W**2)**2), "quintic kernel")
    for j in (0, 1):
        perturb = (h+c)/3-c-j

        def changes(pairs, start):
            values = [start]
            for i in range(2):
                v0 = values[-1]
                values.append(expand(D0(v0)+(j-d)*v0+perturb*diff(pairs[i][0], R)))
            return values

        u, v0 = mixed(t, j, q)
        predicted = u.subs(q, 0)*W**2+diff(u, q).subs(q, 0)*2*W*W1-D0(2*W*W1)+v0*R
        zero(G(changes(f, 0), changes(y, -W**2))-predicted, "mixed kernel")

    constant = G([f0, 0, 0], [y0, 0, 0]).subs(low)
    boundary_resultant(cancel(f0), cancel(constant), cancel(linear/n))

    # Make the 33 columns as actual formal differential monomials.
    fs, ys = symbols("f0:4"), symbols("y0:4")
    columns = []
    for i in range(4):
        columns.append(R*fs[i])
        for j in range(4-i):
            columns.append(jets[j]*ys[i])
            columns.extend(jets[j]*jets[l]*fs[i] for l in range(j, 4-i-j))
        columns.extend(fs[i]*fs[j] for j in range(min(i, 3-i)+1))

    values = {var: z*p+z**2*q for var, (p, q) in zip(fs+ys, f+y)}

    def coefficients(p):
        return Poly(p.xreplace(values), z, R, *jets).as_dict()

    cols = list(map(coefficients, columns))
    rows = sorted(r for r in set().union(*cols) if r[0] in (1, 2))
    mat = Matrix([[col.get(r, 0) for col in cols] for r in rows])
    if mat.shape != (39, 33):
        raise ArithmeticError("unexpected cancellation matrix")
    j = columns.index(W**2*fs[3])
    square = mat[[i for i in range(39) if i not in (21, 25, 26, 28, 32, 34, 35)], :]
    rhs = -square[:, j]
    square.col_del(j)
    matrix = DomainMatrix.from_Matrix(square)
    zero(matrix.det().as_expr()-1255242384360*(t+1)**16*(3*t+2)*(21*t+10),
         "rank minor")
    num, den = matrix.solve_den(DomainMatrix.from_Matrix(rhs))
    vector = [cancel(i/den.as_expr()) for i in num.to_Matrix()]
    for entry in vector:
        Poly(entry, t, domain="QQ")
    vector.insert(j, 1)
    for i, val in enumerate(mat*Matrix(vector)):
        zero(val, f"cancellation row {i}")
    test = sum(p*i for p, i in zip(columns, vector))
    at_zero = {R: R0, W: W0, W1: 0, W2: 0, W3: 0, fs[0]: f0, ys[0]: y0,
               **dict.fromkeys(fs[1:]+ys[1:], 0)}
    value = test.xreplace(at_zero).subs(a, 0)
    nonzero = cancel(value*16*(t+1)*(3*t+4)**4/(3*b**4*t**4))
    if Poly(nonzero, t).degree() != 9:
        raise ArithmeticError("unexpected constant polynomial")
    signs(nonzero.subs(t, 3+s), 1, s)
    signs(nonzero.subs(t, -3-s), -1, s)

    # Linear perturbation by M, with DM=j*M on each monomial.
    j = symbols("j")
    perturbation = ((h+c)/3-c-j)
    first = {}
    for variables, pairs, change in [(fs, f, 0), (ys, y, -W**2)]:
        for i in range(4):
            first[variables[i]] = change
            change = expand(D0(change)+(j-d)*change+perturbation*diff(pairs[i][0], R))
    correction = expand(sum(diff(test, v).subs(dict.fromkeys(fs+ys, 0))*first[v]
                            for v in fs+ys))
    zero(correction.coeff(W1, 3)-20, "missing cubic correction")
    zero(diff(correction, W3), "third derivative in the correction")

    # Arbitrary-order proof. At highest grade the two input pairs
    # depend only on W and R. At the next grade use (70) for U.
    def separator(pair):
        a0, a1 = (Poly(p, W, R) for p in pair)
        return (3*a0.nth(4, 0)-11*a0.nth(2, 1)-21*a0.nth(0, 2)
                + 16*a1.nth(5, 0)+12*a1.nth(3, 1))

    for i, pair in enumerate([(R*diff(p, W) for p in f[0]), y[0],
                              (W*diff(p, W) for p in y[0]), (W*p for p in f[0]),
                              (W**2*diff(p, W) for p in f[0]), (0, P*diff(P, W))]):
        zero(separator(pair), f"single jet pair {i}")
    U = [expand((R-W**2)*f[1][i]+4*W1*y[0][i]-2*W*y[1][i]+4*W*W1*f[0][i])
         for i in range(2)]
    for p in U:
        zero(diff(p, W1), "highest jet of U")
    zero(separator(diff(p, W) for p in U)-1620*(t+1)**2, "next grade of U")


def kernels(t, m, q):
    """Quintic coefficients at deficit q from 5m."""
    a5 = 9*(t+1)*((312*t+228)*(q-5*m)+450*t**3+375*t**2+800*t+560)/80
    b5 = 3*(t+1)*((72*t+44)*(q-5*m)+126*t**3+165*t**2+288*t+144)/16
    return a5-b5, b5


def mixed(t, j, s):
    """Coefficient on W^2 and R at x^s in the z M_j term."""
    return ((6*j**2+j*(9*t**2+22*t-8)+216*t**4+741*t**3+882*t**2+420*t+72
             + s*(2*j+33*t**2+52*t+28))/4-s**2,
            -(3*t**2+4*t+4-2*j)*(33*t**2+54*t+24-2*j)/8)


def strip(t, m, rows, shift, N, B, slope, linear=False):
    """Solve the quintic rows. Return normalized W and cubic coefficients.

    Each entry in rows is (slot, deficit). Ordinarily they agree. For
    linear response the slots 3,4,5 stand for p-1,p,p+1, with products
    of two late entries discarded and purely early products omitted there.
    """
    one = t**0
    c = 3*t*(t+2)/2
    g = c+2*m
    hpc = 3*(3*t+2)*(t+1)
    rho = hpc/g
    kappa = rho-1
    w, square, rem, fourth, pair, cubic = ([] for _ in range(6))
    for i, q in rows:
        def product(v, u):
            return sum(v[l]*u[i-l] for l in range(i+1)
                       if not linear or i < 3 or l >= 3 or i-l >= 3)

        def evaluate(value):
            w[i] = value
            square[i] = product(w, w)
            rem[i] = (hpc/(g-q)-1)*square[i]
            fourth[i] = product(square, square)
            pair[i] = product(rem, rem)
            cubic[i] = -product(w, rem)
            return left*product(w, fourth)+right*product(w, pair)

        left, right = kernels(t, m, q)
        for v in (w, square, rem, fourth, pair, cubic):
            v.append(0*one)
        if i == 0:
            leading = evaluate(one)
            continue
        constant = row = evaluate(0*one)
        if i == 1 and slope:
            row += leading
        for j, scale in ((1, N), (0, -3*B/4)):
            l = i-shift+j
            if l >= 0 and scale:
                u, v = mixed(t, j, 2*m-l)
                row += scale*(u*square[l]+v*(rem[l]+square[l]))
        pivot = 5*left+right*kappa*(kappa+4*(hpc/(g-q)-1))
        if not pivot:
            raise ArithmeticError("zero quintic pivot")
        solved = evaluate(-row/pivot)
        if solved+row-constant:
            raise ArithmeticError("quintic row did not cancel")
    return w, cubic


def finite_strips():
    from sympy import GF, primerange, sqrt_mod
    # Equality at p=3, then the linear G cases below |t|=24.
    for p, r in [(3, 0)]+[(i, 1) for i in range(3, 87)]:
        m, d = 2*p-r, 5*p-3*r
        prime, roots = next((l, roots) for l in primerange(1000003, 1001000)
                            if (roots := sqrt_mod(4*d*pow(3, -1, l), l, all_roots=True)))
        if len(roots) != 2 or roots[0] == roots[1]:
            raise ArithmeticError("need two distinct leading roots")
        for root in roots:
            t = GF(prime)(root)

            def solve(N, B):
                last = p+2 if r else 2*p
                return strip(t, m, enumerate(range(last+1)), p, N, B, r)[1]

            if not r:
                if not solve(0*t, t**0)[2*p]:
                    raise ArithmeticError("equality cubic")
                continue
            base = solve(0*t, 0*t)
            unit = solve(t**0, 0*t)
            N = base[p-1]/(t/2+base[p-1]-unit[p-1])
            v, w = solve(N, 0*t), solve(N, t**0)
            if v[p-1] != t*N/2:
                raise ArithmeticError("failed linear boundary equation")
            if not (v[p+1]*w[p+2]-v[p+2]*w[p+1]):
                raise ArithmeticError(f"affine cubic rows at p={p}, t={root} mod {prime}")


def large_strips():
    from sympy import QQ
    from sympy.polys.fields import field
    _, T = field("T", QQ)
    p = (3*T**2+12)/20
    m = 2*p-1

    def response(N, B):
        rows = enumerate((0, 1, 2, p-1, p, p+1))
        return strip(T, m, rows, 4, N, B, True, linear=True)[1][3:]

    alpha = response(T**0, 0*T)
    beta = response(0*T, T**0)[1:]
    for value, (low, high, scale) in zip(alpha+beta, [
            (-1, 1, 4), (-1, 1, 8), (-1, 1, 8), (-16, -12, 100), (-1, 1, 900)]):
        for v in (scale*value-low, high-scale*value):
            check_signs(v.as_expr().subs(symbols("T"), t), 24, "linear response")


def check_signs(value, shift, label):
    """Both half-lines |t| >= shift. Test the numerator and denominator separately."""
    from sympy import cancel
    numerator, denominator = cancel(value).as_numer_denom()
    for sign in (-1, 1):
        direction = 1
        for pol in (numerator, denominator):
            coeffs = Poly(pol.subs(t, sign*(t+shift)), t).all_coeffs()
            if coeffs[-1] == 0 or any(a*coeffs[-1] < 0 for a in coeffs):
                raise ArithmeticError(f"unresolved sign for {label}, sign {sign}")
            direction *= 1 if coeffs[-1] > 0 else -1
        if direction != 1:
            raise ArithmeticError(f"failed {label}")


def strip_bounds():
    from sympy import Rational
    d = 3*t**2/4
    for r in (0, 1):
        m = (2*d+r)/5
        p = 3*m-d
        g = 3*t*(t+2)/2+2*m
        rho = 3*(3*t+2)*(t+1)/g
        kappa = rho-1

        def data(q):
            a5, b5 = kernels(t, m, q)
            total = a5+b5*kappa**2
            pivot = 5*a5+b5*kappa*(kappa+4*(rho*g/(g-q)-1))
            return total, b5, pivot

        # The pivot times g-q is quadratic in q. Bernstein coefficients on [0,m].
        v0, vm, vh = [(g-q)*data(q)[2] for q in (0, m, m/2)]
        for term in (v0, vm, 2*vh-(v0+vm)/2):
            check_signs(term, 3, "quintic pivot")
        u, v = mixed(t, 1, 2*m)
        q = p-1
        det = t*data(q)[2]/2 + (u+rho*v)*(3-rho-2*rho*g/(g-q))
        check_signs(t*det, 3, "linear jet determinant")
    # The remaining bounds concern r=1 only.
    check_signs(kappa, 24, "cubic weight")
    check_signs(Rational(1, 8)-rho*(p+1)/(kappa*(g-p-1)), 24, "multiplier")
    for q in (0, p+1):
        total, b5, _ = data(q)
        for v in (total, b5, 3*total-2*b5*kappa**2):
            check_signs(v, 24, "quintic weights")
    check_signs(6*data(0)[0]-data(1)[2], 24, "initial cubic coefficient")


def boundary_resultant(f0, g0, g1):
    """The box in (83), parametrized by two positive variables."""
    from sympy import resultant
    X, Y, s = symbols("X Y s")
    first = (f0.subs(a, 1)-X).as_numer_denom()[0]
    second = (t*g0.subs(a, 1)+Y*g1.subs(a, 1)).as_numer_denom()[0]
    res = Poly(resultant(first, second, b), t, X, Y)
    nx, ny = res.degree(X), res.degree(Y)
    box = Poly(sum(v*t**i*(-9-5*X)**j*(50*(1+X))**(nx-j)
                   * (1-Y)**k*(4*(1+Y))**(ny-k)
                   for (i, j, k), v in res.terms()), t, X, Y)
    for sign in (-1, 1):
        shift = Poly(sum(v*sign**i*(s+24)**i*X**j*Y**k
                         for (i, j, k), v in box.terms()), s, X, Y)
        if shift.TC() == 0 or any(v*shift.TC() < 0 for v in shift.coeffs()):
            raise ArithmeticError("boundary resultant")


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
    differential_descent()
    strip_bounds()
    large_strips()
    finite_strips()
    index_two()
    dyadic()
    print("GGV jets, descents, rank, both extremal exclusions, parity and lifted balance checks passed.")
