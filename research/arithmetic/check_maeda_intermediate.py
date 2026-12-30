"""Weight 388 ramification test. CPython 3.12.3, python-flint 0.9.0."""
from math import comb, gcd, prod

from flint import fmpz, fmpz_mat, fmpz_mod_poly_ctx, fmpz_poly
from flint import fq_default_ctx, fq_default_poly_ctx, nmod_mat, nmod_poly

from check_maeda_projectors import hecke, require


K, D = 388, 32
PINS = {2: 3725, 3: 1414, 5: 450, 7: 226, 11: 82, 13: 60, 17: 34,
        19: 28, 23: 21, 29: 2, 43: 26, 71: 2, 97: 14}


def operators(k=K):
    d = k//12
    ops = hecke(k, [p for p in range(2, d+1) if fmpz(p).is_prime()])
    ops[1] = fmpz_mat([[int(i == j) for j in range(d)] for i in range(d)])
    for m in range(2, d+1):
        if m not in ops:
            p = next(p for p in range(2, m) if m % p == 0)
            n = m//p
            ops[m] = ops[p]*ops[n]
            if n % p == 0:
                ops[m] -= p**(k-1)*ops[n//p]
        require(ops[m]*ops[2] == ops[2]*ops[m], "commutation")
    return ops


def trace_matrix(ops):
    d = len(ops)
    # trace(T_i T_j) is the dot product after transposing T_j.
    rows = [ops[j] for j in range(1, d+1)]
    F = fmpz_mat([a.entries() for a in rows])*fmpz_mat(
        [a.transpose().entries() for a in rows]).transpose()
    require(F == F.transpose() and F[0, 0] == d and
            F[1, 1] == sum((ops[2]**2).entries()[::d+1]), "trace controls")
    return F


def cofactor_gcd(F):
    minor = fmpz_mat([row[1:] for row in F.tolist()[1:]])
    return gcd(int(F.det()), int(minor.det()))


def candidates(ops):
    c = cofactor_gcd(trace_matrix(ops))
    require(c == prod(p**e for p, e in PINS.items()) and
            all(fmpz(p).is_prime() for p in PINS), "cofactor support")


def reduction(g, p):
    return nmod_poly([int(c % p) for c in g.coeffs()], p)


def factors(r, p):
    """Check factor product, distinctness and irreducibility over F_p."""
    a, terms = r.factor()
    check = nmod_poly([int(a)], p)
    x = nmod_poly([0, 1], p)
    for h, e in terms:
        n = h.degree()
        require(e >= 1 and n >= 1 and h[n] == 1 and h.gcd(check) == 1, "monic factors")
        y = x % h
        for j in range(1, n+1):
            y = y.pow_mod(p, h)
            if j < n and n % j == 0:
                require(h.gcd(y-x) == 1, "proper subdegree")
        require(y == x % h, "Frobenius identity")
        check *= h**e
    require(check == r, "residual product")
    return terms


def nonlinear(g, p, h, m):
    """Work over the unramified ring with generator s satisfying H(s)=0."""
    coeff = list(map(int, h.coeffs()))
    H = fmpz_poly(coeff)
    k = fq_default_ctx(modulus=fmpz_mod_poly_ctx(p)(coeff), var="a")
    R = fq_default_poly_ctx(k)

    def visit(a, depth, cost, degree):
        # g(a+p^depth X)/p^cost over Z[s]/H, followed by reduction.
        out = []
        for j in range(g.degree()+1):
            t = fmpz_poly([int(g[i])*comb(i, j) for i in range(j, g.degree()+1)])
            c = (t(a) % H)*p**(j*depth)
            require(all(b % p**cost == 0 for b in c.coeffs()), "extension scaling")
            out.append(k([int(b//p**cost % p) for b in c.coeffs()]))
        r = R(out)
        require(r.degree() == degree, "extension degree")
        if r.gcd(r.derivative()) == 1:
            return
        require(p == 3 and depth == 1, "unexpected repeated extension root")
        # A unique repeated root of multiplicity two, all other roots simple.
        x = R.gen()
        for root, e in r.roots():
            if e > 1:
                u, rem = divmod(r, (x-root)**2)
                require(e == 2 and rem == 0 and u(root) != 0 and
                        u.gcd(u.derivative()) == 1, "residual double root")
                b = fmpz_poly(list(map(int, root.to_list())))
                return visit(a+p*b, 2, cost+2, 2)
        raise ArithmeticError("missing double root")

    visit(fmpz_poly([0, 1]), 1, m, m)


def local(f, p):
    """Return double roots which become ramified quadratic pairs."""
    require(p > 2 and fmpz(p).is_prime(), "odd residual characteristic")
    ramified = []

    def visit(g, degree, path):
        require(len(path) <= 64, "unresolved lifting depth")
        r = reduction(g, p)
        require(r.degree() == degree, "scaled degree")
        terms = factors(r, p)
        if p == 71 and not path:
            require(sorted((h.degree(), e) for h, e in terms)
                    == [(1, 1)]*7+[(1, 2)]*6+[(2, 1)]*5+[(3, 1)], "isolated triple")
        for h, m in terms:
            if m == 1:
                continue
            if h.degree() > 1:
                nonlinear(g, p, h, m)
                continue
            a = int(-h[0]) % p
            if m == 2 and g(a) % p**2 != 0:
                ramified.append(path+(a,))
                continue
            z = g(fmpz_poly([a, p]))
            require(all(c % p**m == 0 for c in z.coeffs()), "integral substitution")
            visit(z//p**m, m, path+(a,))

    visit(f, f.degree(), ())
    return sorted(ramified)


def at23(f):
    p = 23
    x = nmod_poly([0, 1], p)
    degrees, mult = [], {}
    for h, m in factors(reduction(f, p), p):
        if h.degree() == 1:
            mult[int(-h[0]) % p] = m
        if h == x+2:
            require(m == 4, "quartet")
        elif h.degree() == 1:
            z = f(fmpz_poly([int(-h[0]) % p, p]))
            require(all(c % p**m == 0 for c in z.coeffs()), "integral substitution")
            u = reduction(z//p**m, p)
            require(u.degree() == m and sum(u(i) == 0 for i in range(p)) == m, "split")
            degrees.extend([1]*m)
        else:
            require(m == 1, "unramified")
            degrees.append(h.degree())
    require(sorted(degrees) == [1]*26+[2], "remaining orbits")
    z = f(fmpz_poly([-2, 1]))
    require(z[0] % p**3 == 11*p**2 and z[1] % p**2 == 0 and
            z[2] % p**2 == 18*p and z[3] % p == 0 and z[4] % p == 3, "quartic scaling")
    require(11+18*x**2+3*x**4 == 3*(x**2-3)*(x**2-14) and
            pow(3, 11, p) == 1 and pow(14, 11, p) == p-1, "square classes")
    return mult


def order23(ops, mult):
    p, d = 23, D
    require(max(mult.values()) <= 5, "primary dimension bound")
    # Dimensions of simultaneous generalized eigenspaces of T_2 and T_5.
    I = nmod_mat([[int(i == j) for j in range(d)] for i in range(d)], p)
    s, t = (nmod_mat([[int(z) % p for z in row] for row in ops[j].tolist()], p)
            for j in (2, 5))
    require(s*t == t*s, "commuting")
    powers = [((t-b*I)**5).tolist() for b in range(p)]
    output = []
    for a, m in mult.items():
        A = s-a*I
        u = (A**m).tolist()
        sizes = [d-nmod_mat(u+v, p).rank() for v in powers]
        sizes = sorted(b for b in sizes if b)
        require(sum(sizes) == m and len(sizes) == d-A.rank(), "cyclic summands")
        output.extend(sizes)
        if a == 21:
            require(sizes == [4], "quartic summand")
    require(sorted(output) == [1]*8+[2]*9+[4], "order factors")


def controls(f, ops, mult):
    x = fmpz_poly([0, 1])
    require(local(x**2-3, 3) == [(0,)] and not local(x**2-9, 3)
            and not local(x**2+9, 3)
            and not local((x**2+1)**2-9, 3), "quadratic controls")
    for test in (lambda: at23(f+23), lambda: local(x**3-3, 3),
                 lambda: order23({2: ops[2], 5: ops[2]}, mult)):
        try:
            test()
        except ArithmeticError:
            continue
        raise ArithmeticError("accepted invalid local certificate")


def main():
    ops = operators()
    f = ops[2].charpoly()
    require(f.degree() == D and fmpz(409).is_prime() and factors(reduction(f, 409), 409)
            == [(reduction(f, 409), 1)], "irreducible degree 32")
    candidates(ops)
    print("388 irreducible mod 409, cofactor gcd", PINS)
    mult = at23(f)
    order23(ops, mult)
    controls(f, ops, mult)
    print("23: 26 singletons, three quadratic characters, nine rational congruence pairs")
    for p in PINS:
        if p in (2, 23):
            continue
        v = local(f, p)
        require(v == {71: [(8,), (28,), (33,)], 97: [(93, 20)]}.get(p, []), "ramification")
        print(p, "ramified pairs", v)


if __name__ == "__main__":
    main()
