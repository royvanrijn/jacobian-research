"""Exact collision calculations for Gaussian angular moments, Lemma AE.

Run from the root with CPython 3.12.3 and SymPy 1.14.0.
All data are generated here. No floating point approximations are used.
"""
import sympy as sp

x, S, P, u, a, b, T = sp.symbols("x S P u a b T")
D = 10*P + 5*S + 1
R = sp.Rational


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def exact_div(f, h, *variables):
    return sp.Poly(f, *variables, domain=sp.QQ).exquo(
        sp.Poly(h, *variables, domain=sp.QQ)).as_expr()


def monic(f, var):
    return sp.Poly(f, var, domain=sp.QQ).monic().as_expr()


def cubic(A, B):
    return 6*x**3 - 5*A*x**2 + (4*B-A)*x + 2*B


def denominator(A, B):
    return (x-1)*(x**2-A*x+B)


def paired_equations(scale, U):
    # U = scale*u, where u is the third critical point.
    A, B = 6*(S*scale + U)/5, -3*P*U
    quadratic = x**2 - S*x + P

    def linear_terms(h):
        r = sp.rem(h, quadratic, x)
        return r.coeff(x), r.subs(x, 0)

    def difference(first, second):
        # [first(s)second(t)-first(t)second(s)]/(s-t)
        v, w = linear_terms(first)
        z, r = linear_terms(second)
        return sp.expand(v*r-w*z)

    roots = scale*x**2-A*x+B
    K = difference(6*x*(2*x-S)*(scale*x-U), (x-1)*roots)
    f = (x-1)**6*roots
    same = difference(f, x**2)
    v, w = linear_terms(f)
    z, r = linear_terms(x**2)
    opposite = sp.expand(2*P*v*z + S*(v*r+w*z) + 2*w*r)
    return K, same, opposite


def horner(f, left, right):
    """Enclose the polynomial on a closed positive rational interval."""
    lo = hi = 0
    for c in sp.Poly(f, S, domain=sp.QQ).all_coeffs():
        lo, hi = min(lo*left, lo*right)+c, max(hi*left, hi*right)+c
    return lo, hi


def verify_pair(K, equation, degree, prime, left, right):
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

        if not reduce_f(D*P*(P-S+1)*(S**2-4*P)):
            continue
        count += 1
        H = sp.Poly(h, S, domain=sp.QQ).clear_denoms(convert=True)[1]
        mod = sp.Poly(H.as_expr(), S, modulus=prime)
        require(H.degree() == degree == mod.degree() and mod.is_irreducible,
                "irreducibility of surviving factor")
        require(0 < left < right and h.subs(S, left)*h.subs(S, right) < 0,
                "real conjugate")
        require(not reduce_f(P).has(P), "P must be determined by S")
        A = 6*(2*P*S-P+S**2)
        B = 3*P*(5*P+S)
        bounds = [horner(reduce_f(f), left, right) for f in (D, A, B)]
        require(all(lo > 0 for lo, hi in bounds), "conjugate sign")
        print("degree", degree, "mod", prime, "on", left, right,
              "lower integer bounds for D, Da, Db:", *(sp.floor(lo) for lo, hi in bounds))
    require(count == 1, "unexpected surviving family")


def pairs():
    Q = x**2-S*x+P
    A, B = 6*(S+u)/5, -3*P*u
    require(sp.expand(cubic(A, B) - 6*Q*(x-u) + 6*x*(D*u+5*P+S)/5) == 0,
            "third point constraint")
    K, same, opposite = [f.subs({S: -R(1, 3), P: R(1, 15)})
                         for f in paired_equations(1, u)]
    for h in (same, opposite):
        require(sp.degree(sp.gcd(K, h), u) == 0, "exceptional denominator")
    K, same, opposite = paired_equations(D, -5*P-S)
    K = exact_div(K, P, P, S)
    verify_pair(K, exact_div(same, P*(4*P-S**2), P, S), 5, 5,
                R(997, 1000), R(998, 1000))
    verify_pair(K, exact_div(opposite, P, P, S), 12, 13,
                R(17236, 10000), R(17237, 10000))


def triples():
    g = cubic(a, b)
    H = denominator(a, b)
    # Reciprocal curvatures, counted with multiplicity.
    char = sp.Poly(sp.resultant(g, x*g.diff(x)*T-H, x), T)
    L, M, N, _ = char.all_coeffs()
    heron = exact_div(M**2 - 4*L*N, b*L, a, b)

    def terms(f):
        r = sp.rem(f, g, x)
        return [r.coeff(x, j) for j in range(3)]

    A, B, C = terms((x-1)**12*(x**2-a*x+b)**2)
    U, V, W = terms(x**4)
    first = exact_div(A*V-B*U, b**2, a, b)
    second = exact_div(A*W-C*U, b, a, b)

    def eliminate(var, keep):
        r = sp.gcd(sp.resultant(heron, first, var),
                   sp.resultant(heron, second, var))
        return monic(r, keep)

    ra, rb = eliminate(b, a), eliminate(a, b)
    require(ra == monic(a**2*(125*a**2+675*a+486), a), "a projection")
    require(rb == monic(b**2*(1000*b**2-6075*b+243), b), "b projection")
    basis = sp.groebner([ra, exact_div(rb, b**2, b), heron, first, second],
                        b, a, domain=sp.QQ)
    require(basis.reduce(sp.discriminant(g, x))[1] == 0, "three simple contacts")
    print("triple collision forces zero discriminant")


if __name__ == "__main__":
    pairs()
    triples()
