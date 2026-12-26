"""Exact collision calculations for Gaussian angular moments, Lemma AE.

Run from the root with CPython 3.12.3 and SymPy 1.14.0.
All data are generated here. No floating point approximations are used.
"""
import sympy as sp

x, S, P, u, a, b, T = sp.symbols("x S P u a b T")
R = sp.Rational


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def exact_div(f, h, *variables):
    return sp.Poly(f, *variables, domain=sp.QQ).exquo(
        sp.Poly(h, *variables, domain=sp.QQ)).as_expr()


def monic(f, var):
    return sp.Poly(f, var, domain=sp.QQ).monic().as_expr()


def cubic(m, p, A, B):
    d = m+2-p
    return (d*x**3 + (p-2-(d-1)*A)*x**2
            + ((d-2)*B-(p-1)*A)*x + p*B)


def coefficients(m, p, scale, U):
    d = m+2-p
    return ((d*(S*scale+U)+(p-2)*scale)/(d-1), -d*P*U/p)


def denominator(A, B):
    return (x-1)*(x**2-A*x+B)


def paired_equations(m, p, scale, U):
    # U = scale*u, where u is the third critical point.
    A, B = coefficients(m, p, scale, U)
    quadratic = x**2 - S*x + P

    def linear_terms(h):
        r = sp.expand(sp.rem(h, quadratic, x))
        return r.coeff(x), r.subs(x, 0)

    def difference(first, second):
        # [first(s)second(t)-first(t)second(s)]/(s-t)
        v, w = linear_terms(first)
        z, r = linear_terms(second)
        return sp.expand(v*r-w*z)

    roots = scale*x**2-A*x+B
    K = difference((m+2-p)*x*(2*x-S)*(scale*x-U), (x-1)*roots)
    f = (x-1)**m*roots
    same = difference(f, x**p)
    v, w = linear_terms(f)
    z, r = linear_terms(x**p)
    opposite = sp.expand(2*P*v*z + S*(v*r+w*z) + 2*w*r)
    return K, same, opposite


def horner(f, left, right, var=S):
    """Enclose the polynomial on a closed rational interval."""
    lo = hi = 0
    for c in sp.Poly(f, var, domain=sp.QQ).all_coeffs():
        products = lo*left, lo*right, hi*left, hi*right
        lo, hi = min(products)+c, max(products)+c
    return lo, hi


def verify_pair(K, equation, D, A, B, degree, prime, left, right):
    res = sp.Poly(sp.resultant(K, equation, P), S, domain=sp.QQ)
    require(not res.is_zero, "zero pair resultant")
    # Verify the full product identity, irrespective of how it was factored.
    unit, factors = sp.factor_list(res.as_expr(), S)
    require(sp.expand(unit*sp.prod(h**m for h, m in factors)) == res.as_expr(),
            "pair resultant product")
    count = 0
    for h, _ in factors:
        basis = sp.groebner([K, equation, h], P, S, domain=sp.QQ)

        def reduce_f(f):
            return basis.reduce(sp.expand(f))[1]

        if not reduce_f((D*P*(P-S+1)*(S**2-4*P))**2):
            continue
        count += 1
        H = sp.Poly(h, S, domain=sp.QQ).clear_denoms(convert=True)[1]
        mod = sp.Poly(H.as_expr(), S, modulus=prime)
        require(H.degree() == degree == mod.degree() and mod.is_irreducible,
                "irreducibility of surviving factor")
        require(0 < left < right and h.subs(S, left)*h.subs(S, right) < 0,
                "real conjugate")
        require(not reduce_f(P).has(P), "P must be determined by S")
        bounds = [horner(reduce_f(f), left, right) for f in (D, A, B)]
        require(all(lo > 0 for lo, hi in bounds), "conjugate sign")
        print("degree", degree, "mod", prime, "on", left, right,
              "lower integer bounds for D, Da, Db:", *(sp.floor(lo) for lo, hi in bounds))
    require(count == 1, "unexpected surviving family")


def pairs(m, p, intervals):
    d = m+2-p
    D = (d-2)*(d-1)*P+p*(d-1)*S+p*(p-1)
    U = -p*((d-1)*P+(p-1)*(S+R(p-2, d)))
    Q = x**2-S*x+P
    A, B = coefficients(m, p, 1, u)
    require(sp.expand(cubic(m, p, A, B)-d*Q*(x-u)+d*x*(D*u-U)/(p*(d-1))) == 0,
            "third point constraint")
    # D=0 implies U=0. Solve the nonsingular pair of linear equations.
    matrix, rhs = sp.linear_eq_to_matrix([D, U], [S, P])
    root = matrix.inv()*rhs
    print("exceptional (S,P)", tuple(root))
    if root[1] != 0:
        exceptional = dict(zip([S, P], root))
        K, same, opposite = [f.subs(exceptional)
                             for f in paired_equations(m, p, 1, u)]
        for eq in (same, opposite)[:len(intervals)]:
            require(sp.degree(sp.gcd(K, eq), u) == 0, "exceptional denominator")

    A, B = coefficients(m, p, D, U)
    K, same, opposite = paired_equations(m, p, D, U)
    K = exact_div(K, P, P, S)
    require(len(intervals) == (1 if p == 3 else 2), "value tests")
    for eq, params in zip((same, opposite), intervals):
        verify_pair(K, eq, D, A, B, *params)


def mixed_cubic(double, simple):
    return (7*x**3-(5*double+6*simple+1)*x**2
            + (4*double*simple-double)*x+2*double*simple)


def mixed_pair(K, equation, bad, D, N, degree, prime, left, right):
    res = sp.Poly(sp.resultant(K, equation, b), u, domain=sp.QQ)
    require(not res.is_zero, "zero mixed resultant")
    unit, factors = sp.factor_list(res.as_expr(), u)
    require(sp.expand(unit*sp.prod(h**m for h, m in factors)) == res.as_expr(),
            "mixed resultant product")
    count = 0
    for h, _ in factors:
        if sp.degree(h, u) <= 4:
            gb = sp.groebner([K, equation, h], b, u, domain=sp.QQ)
            r = gb.reduce(sp.expand(bad))[1]
            require(gb.reduce(sp.expand(r**2))[1] == 0, "mixed degeneracy")
            continue
        count += 1
        H = sp.Poly(h, u, domain=sp.QQ).clear_denoms(convert=True)[1]
        mod = sp.Poly(H.as_expr(), u, modulus=prime)
        require(H.degree() == degree == mod.degree() and mod.is_irreducible,
                "mixed irreducibility")
        require(left < right < 0 and h.subs(u, left)*h.subs(u, right) < 0,
                "mixed real conjugate")

        def reduce_u(f):
            return sp.expand(sp.rem(f, h, u, domain=sp.QQ[b]))

        # Each pseudo-remainder vanishes at every admissible common zero.
        v, w = reduce_u(equation), reduce_u(K)
        while sp.degree(w, b) > 1:
            v, w = w, reduce_u(sp.prem(v, w, b))
        require(sp.degree(w, b) == 1, "mixed linear relation")
        rb = reduce_u(-w.subs(b, 0)*sp.invert(w.coeff(b), h, u))
        dn = reduce_u(D.subs(b, rb))
        rc = reduce_u(N.subs(b, rb)*sp.invert(dn, h, u))
        # Narrow the rational enclosure before evaluating the two polynomials.
        poly = sp.Poly(h, u, domain=sp.QQ)
        for _ in range(160):
            mid = (left+right)/2
            if poly.eval(left)*poly.eval(mid) < 0:
                right = mid
            else:
                left = mid
        require(poly.eval(left)*poly.eval(right) < 0, "mixed root enclosure")
        bounds = [horner(f, left, right, u) for f in (rb, rc)]
        require(all(lo > 0 for lo, hi in bounds), "mixed conjugate sign")
        print("degree", degree, "mod", prime, "after bisection",
              "lower bounds in thousandths:", *(sp.floor(1000*lo) for lo, hi in bounds))
    require(count == 1, "unexpected mixed family")


def mixed_pairs():
    # b is the double root, N/D the simple root, u the third critical point.
    D = 4*b*u+2*b-6*u**2
    N = -7*u**3+(1+5*b)*u**2+b*u
    require(sp.cancel(N.subs(b, 3*u**2/(2*u+1)) - u**2*(u-1)**2/(2*u+1)) == 0,
            "mixed exceptional denominator")
    A = ((5*b+1)*D+6*N)/7-u*D
    B = exact_div(-2*b*N, 7*u, b, u)
    Q = D*x**2-A*x+B
    require(sp.expand(D*mixed_cubic(b, N/D)-7*Q*(x-u)).cancel() == 0,
            "mixed factorization")

    def linear_terms(f):
        r = sp.expand(sp.prem(f, Q, x))
        return r.coeff(x), r.subs(x, 0)

    def difference(first, second):
        v, w = linear_terms(first)
        z, r = linear_terms(second)
        return v*r-w*z, 2*B*v*z+A*(v*r+w*z)+2*D*w*r

    bad = D*b*u*(b-1)*N*(D-N)*(b*D-N)*(A**2-4*D*B)*Q.subs(x, u)

    def strip(f):
        f = sp.expand(f)
        require(f != 0, "zero mixed equation")
        while True:
            h = sp.gcd(bad, f)
            if not h.has(u, b):
                return f
            f = exact_div(f, h, b, u)

    K = strip(difference(x*(2*D*x-A)*(x-u), (x-1)*(x-b)*(D*x-N))[0])
    same, opposite = difference((x-1)**6*(x-b)**2*(D*x-N), x**2)
    mixed_pair(K, strip(same), bad, D, N, 14, 17,
               R(-295972156391, 10**12), R(-295972156390, 10**12))
    mixed_pair(K, strip(opposite), bad, D, N, 26, 293,
               R(-74997175852, 10**12), R(-74997175851, 10**12))


def strip_powers(f, var):
    f = sp.expand(f)
    require(f != 0, "unexpected zero minor or projection")
    while f.subs(var, 0) == 0:
        f = exact_div(f, var, a, b)
    return f


def triples(m, p, mixed=False):
    if mixed:
        require((m, p) == (6, 2), "mixed profile")
        # In this function a is the double root and b the simple one.
        g = mixed_cubic(a, b)
        H = (x-1)*(x-a)*(x-b)
        roots = (x-a)**2*(x-b)
    else:
        g = cubic(m, p, a, b)
        H = denominator(a, b)
        roots = x**2-a*x+b
    # Reciprocal curvatures, counted with multiplicity.
    char = sp.Poly(sp.resultant(g, x*g.diff(x)*T-H, x), T)
    L, M, N, _ = char.all_coeffs()
    heron = exact_div(M**2 - 4*L*N, a*b*L if mixed else b*L, a, b)

    def terms(f):
        r = sp.expand(sp.rem(f, g, x))
        return [r.coeff(x, j) for j in range(3)]

    power = 1 if p == 3 else 2
    A, B, C = terms((x-1)**(power*m)*roots**power)
    U, V, W = terms(x**(power*p))
    first = strip_powers(B*W-C*V if p == 1 else A*V-B*U, b)
    second = strip_powers(A*W-C*U, b)

    def eliminate(var, keep):
        r = sp.gcd(sp.resultant(heron, first, var),
                   sp.resultant(heron, second, var))
        return monic(r, keep)

    ra, rb = eliminate(b, a), eliminate(a, b)
    print("projections", sp.factor(ra), sp.factor(rb))
    basis = sp.groebner([ra, strip_powers(rb, b), heron, first, second],
                        b, a, domain=sp.QQ)
    require(basis.reduce((a if mixed else 1)*sp.discriminant(g, x))[1] == 0, "three simple contacts")
    print("triple collision forces zero discriminant")


def run():
    data = {
        (6, 2): [(5, 5, R(997, 1000), R(998, 1000)),
                 (12, 13, R(17236, 10000), R(17237, 10000))],
        (7, 3): [(6, 17, R(1579416, 10**6), R(1579417, 10**6))],
        (6, 1): [(8, 29, R(1452373, 10**6), R(1452374, 10**6)),
                 (12, 11, R(903403, 10**6), R(903404, 10**6))],
        (7, 2): [(8, 67, R(647536, 10**6), R(647537, 10**6)),
                 (13, 29, R(1325711, 10**6), R(1325712, 10**6))],
    }
    for (m, p), intervals in data.items():
        print("profile", m, p)
        pairs(m, p, intervals)
        triples(m, p)
    print("mixed profile")
    mixed_pairs()
    triples(6, 2, mixed=True)


if __name__ == "__main__":
    run()
