"""Isolate and factor the classical T_2 slope polynomials in BUZZARD_FIELDS.md.

Run with CPython 3.12.3 and python-flint 0.9.0. No p-adic factorization oracle.
"""

from flint import fmpz_mat, fmpz_poly as Poly


BITS, OUTPUT = 96, 48
X = Poly([0, 1])
PHI3 = X**2+X+1
PHI5 = X**4+X**3+X**2+X+1

# k, slope, left vertex, right vertex, non-linear factor type
CASES = (
    (30, 6, 0, 2, "U2"),
    (154, 12, 1, 4, "U2"),
    (1062, 18, 2, 6, "U2"),
    (4146, 24, 3, 8, "U2"),
    (4158, 30, 4, 10, "U4"),
    (4164, 33, 5, 11, "U4"),
    (131146, 36, 5, 12, "U2"),
    (524374, 42, 6, 14, "U2"),
    (2097250, 48, 7, 16, "U2"),
    (2097262, 54, 8, 18, "R4"),
    (2097268, 57, 9, 19, "R4"),
)


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def valuation(c):
    n = int(c)
    return (n & -n).bit_length()-1 if n else float("inf")


def reduce_poly(f, bits):
    return Poly([int(c) % (1 << bits) for c in f.coeffs()])


def fourier_square(k, m, precision):
    """First m rows and columns in the unscaled triangular level-one basis."""
    K, e = k//4, k//2 % 2
    n = 2*m+1

    def eisenstein(t, c):
        sigma = [0]*n
        for i in range(1, n):
            for j in range(i, n, i):
                sigma[j] += i**t
        return Poly([1]+[c*x for x in sigma[1:]])

    def power(f, t):
        out = Poly([1])
        while t:
            if t % 2:
                out = (out*f).truncate(n)
            t //= 2
            f = (f*f).truncate(n)
        return out

    e4, e6 = eisenstein(3, 240), eisenstein(5, -504)
    cube = (e4**3).truncate(n)
    delta, rem = divmod(cube-(e6**2).truncate(n), Poly([1728]))
    require(not rem and delta[1] == 1, "Delta")
    g = power(e4, K-e-3*m)
    if e:
        g = (g*e6).truncate(n)
    powers = [g]
    for _ in range(m-1):
        powers.append((powers[-1]*cube).truncate(n))
    cols = []
    q = Poly([1])
    for j in range(1, m+1):
        q = (q*delta).truncate(n)
        cols.append((q*powers[m-j]).truncate(n))
    basis = fmpz_mat([[c[i] for c in cols] for i in range(1, m+1)])
    correction = 1 << (k-1) if k-1 < precision else 0
    hecke = fmpz_mat([[c[2*i]+(correction*c[i//2] if i % 2 == 0 else 0)
                       for c in cols] for i in range(1, m+1)])
    return basis.inv(integer=True)*hecke


def tail(s, m):
    # Minimize 2i^2-(s+3)i over positive integers.
    i = max(1, (s+5)//4)
    return 2*i*i-(s+3)*i+4*(m+1)


def isolate(f, left, right, m, bits):
    """Lift the monic unit-root factor, allowing degree loss in the cofactor."""
    mod2 = reduce_poly(f, 1)
    h = X**(m-right)
    g, rem = divmod(mod2, h)
    require(not rem and g[0] == 1 and g.degree() == right-left, "wrong segment")
    # (g-1)/X is an inverse of X modulo g in characteristic two.
    inv = Poly([1])
    for _ in range(m-right):
        inv = reduce_poly((inv*((g-1)//X)) % g, 1)
    require(reduce_poly((inv*h) % g, 1) == 1, "Hensel inverse")
    for j in range(1, bits):
        err = reduce_poly((f-g*h)//(1 << j), 1)
        dg = reduce_poly((err*inv) % g, 1)
        dh = reduce_poly((err-dg*h)//g, 1)
        g += dg*(1 << j)
        h += dh*(1 << j)
    require(not reduce_poly(f-g*h, bits), "lifted product")
    return g


def slope_factor(k, s, left, right, bits=BITS):
    d = (k//4-k//2 % 2)//3
    require(k >= 12 and k % 2 == 0 and 0 <= left < right <= d, "domain")
    # Start with the requested endpoint and grow until the true minimum is known.
    m = right
    while True:
        T = fourier_square(k, m, s*m+bits)
        coeffs = T.charpoly().coeffs()[::-1]
        vals = [valuation(c)-s*i for i, c in enumerate(coeffs)]
        y = min(vals)
        if m == d or tail(s, m) >= y+bits:
            break
        m = min(d, m+(y+bits-tail(s, m)+3)//4)
    require(vals.index(y) == left and m-vals[::-1].index(y) == right, (k, "vertices"))
    scaled = [int(c) >> (i*s+y) if i*s+y >= 0 else int(c) << (-i*s-y)
              for i, c in enumerate(coeffs)]
    f = reduce_poly(Poly(scaled[::-1]), bits)
    return isolate(f, left, right, m, bits), m, y


def linear_roots(g):
    """Search the two children of each multiple root. Certify in the original g."""
    roots = []
    derivative = g.derivative()

    def visit(a, depth):
        f = g(a+(1 << depth)*X)
        loss = min(map(valuation, f.coeffs()))
        require(loss < BITS and depth < OUTPUT, "more precision required")
        f = f//(1 << loss)
        for digit in (0, 1):
            if f(digit) % 2:
                continue
            if f.derivative()(digit) % 2 == 0:
                visit(a+(digit << depth), depth+1)
                continue
            b = digit
            for i in range(1, OUTPUT-depth):
                if (f(b) >> i) % 2:
                    b += 1 << i
            root = a+(b << depth)
            w = valuation(derivative(root))
            require(w < OUTPUT and min(BITS, valuation(g(root))) >= OUTPUT+w,
                    ("simple root certificate", root, w))
            roots.append(root)

    visit(0, 0)
    require(len(roots) == len(set(roots)), "duplicate root")
    return sorted(roots)


def split(g, kind):
    roots = linear_roots(g)
    product = Poly([1])
    for root in roots:
        product *= X-root
    quotient, rem = divmod(g, product)
    require(not reduce_poly(rem, OUTPUT), "linear division")
    q = reduce_poly(quotient, OUTPUT)
    require(q.degree() == (2 if kind == "U2" else 4), "factor degree")
    if kind == "R4":
        require(reduce_poly(q, 1) == reduce_poly(PHI3**2, 1)
                and min(map(valuation, (q % PHI3).coeffs()), default=BITS) == 1,
                "ramified quartic")
    else:
        require(reduce_poly(q, 1) == (PHI3 if kind == "U2" else PHI5), "unramified")
    return roots, q


def mergers():
    # The minimal valuation for 3r consecutive terms, and the extra cut at r=9.
    def fact(n):
        return n-n.bit_count()

    def cost(r):
        return r+fact(3*r)-fact(r)-fact(r-1)

    require([cost(r) for r in range(1, 10)] == [2, 5, 8, 10, 10, 15, 17, 19, 18],
            "minimum costs")
    for offset in range(32):
        def lower(start, r):
            return (r+sum(min(5, valuation(i)) for i in range(start, start+3*r))
                    -fact(r)-fact(r-1))
        require(max(lower(offset, 9), (lower(offset, 9)+lower(offset+3, 7)+1)//2)
                >= 19, ("two-prefix cost", offset))
    for k, s, left, right, _ in CASES:
        if k % 4 == 2:
            r = right-left-1
            depth = 19 if r == 9 else cost(r)
            require(left == r-1 and s == 6*r and k == 4*(3*r+2**depth)+2,
                    (k, "first weight"))


def nested_blocks():
    """Probe the translated six-index block inside the third merger."""
    from math import factorial, prod

    from flint import fmpq as Q, fmpq_mat

    def rising(x, n, step=1):
        return prod(x+j*step for j in range(n))

    def ratio(i):
        # Consecutive pivot quotient from BC1 (4), after cancelling long products.
        return Q(16*(4*i+1-2*K)*(4*i+3-2*K)*rising(3*i+e-K, 3)*rising(3*i+1-e-2*K, 3),
                 (2*i+1)*(2*i+1-2*K)*rising(2*i+1-K, 2)*rising(4*i-2*K, 4))

    def entry(i, j, upper):
        r = j-i
        if r <= 0 or (upper and r > i):
            return int(i == j)
        h, z = (i, 2*K) if upper else (i-K, K)
        end = j if upper != bool(e) else i
        return Q(2**r*rising(h-r+1, 2*r)*rising(3*i+1-z, r-1)*(3*end-z),
                 factorial(r)*rising(2*i+1-K, r)*rising(2*i+1-2*K*upper, r, 2))

    def fact(n):
        return n-n.bit_count()

    for e in (0, 1):
        r = 1029
        K = 3*r+2-2*e+2**(2*r)
        k = 4*K+2*e
        a = r+1-e
        indices = range(a, a+6)
        L = fmpq_mat([[entry(j, i, False) for j in indices] for i in indices])
        R = fmpq_mat([[entry(i, j, True) for j in indices] for i in indices])
        D = fmpq_mat([[prod(ratio(h) for h in range(a, i)) if i == j else 0
                       for j in indices] for i in indices])
        block = L*D*R
        require(all(c.denominator % 2 for c in block.entries()), "translated integrality")
        ones = {(i, 5-i) for i in range(6)} | {(0, 0), (0, 1), (1, 0)}
        require({(i, j) for i in range(6) for j in range(6)
                 if block[i, j].numerator % 2} == ones, "translated reduction")
        total = 0
        zeros = []
        for i in range(a, a+r+1):
            total += (2*i+fact(k-8*i)+fact(k-8*i-3)+valuation(k-12*i-2)
                      -fact(k-12*i)-fact(k-6*i-1)-(6*r+3-3*e))
            require(total >= 0, "third merger prefix")
            if total == 0:
                zeros.append(i-a+1)
        require(zeros == [1, 2, 4, 5, 6, 1024, 1025, 1026, 1028, 1029, 1030],
                ("third merger ties", zeros))
    print("Both translated 6 by 6 reductions and 1030-term prefixes passed")


def main():
    mergers()
    nested_blocks()
    require(fourier_square(12, 1, 16)[0, 0] == -24, "Delta eigenvalue")
    for k, s, left, right, kind in CASES:
        g, m, y = slope_factor(k, s, left, right)
        if k in (4158, 2097268):
            wider, _, _ = slope_factor(k, s, left, right, 112)
            require(g == reduce_poly(wider, BITS), "precision comparison")
            T = fourier_square(k, right, right*s+BITS)
            trace = sum(T[i, i] for i in range(left, right))
            require(valuation(trace+(int(g[right-left-1]) << s)) == s+(3 if k == 4158 else 1),
                    "isolated diagonal submatrix should give the wrong trace")
        roots, q = split(g, kind)
        print(f"k={k} s={s} m={m} y={y} {len(roots)} linear + {kind}")
        print(f"  roots mod 2^{OUTPUT} = {roots}")
        print(f"  remaining monic factor mod 2^{OUTPUT} = {q}")
    try:
        split(PHI3**2, "R4")
    except ArithmeticError as exc:
        require(exc.args == ("ramified quartic",), "wrong rejection")
    else:
        raise ArithmeticError("repeated quadratic accepted as a quartic")
    print("Repeated quadratic rejected")


if __name__ == "__main__":
    main()
