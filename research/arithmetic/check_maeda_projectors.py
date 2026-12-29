"""Exact controls for MAEDA_PROJECTORS.md. CPython 3.12 and python-flint 0.9.0."""

from math import isqrt, prod

from flint import fmpq_mat as RationalMatrix
from flint import fmpz, fmpz_mat as Matrix, fmpz_poly as Poly


# A row divided by E gives the coordinates on T_1,...,T_d.
# The list of primes gives the discriminant of the enlarged lattice.
LATTICES = {
    32: (24, [[24, 0], [0, 1]], [67, 273067]),
    64: (
        130427781120,
        [
            [54, 187136, 2194452, 794649312, 1962307019],
            [0, 93184, 2515968, 382112640, 1613387776],
            [0, 0, 1797120, 0, 562857984],
            [0, 0, 0, 2037934080, 0],
            [0, 0, 0, 0, 1449197568],
        ],
        [
            677, 68745544589, 299904831607,
            20964225260001031132781591551961985217997520747645872320888151,
        ],
    ),
}


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def valuation(x):
    x = int(x)
    require(x != 0, "valuation of zero")
    return (x & -x).bit_length()-1


def forms(k, limit):
    """Integral h_j through q^limit. Use Jacobi's cube of the Euler product."""
    def mul(f, g):
        return (f*g).truncate(limit+1)

    def power(f, m):
        v = Poly([1])
        while m:
            if m % 2:
                v = mul(v, f)
            m //= 2
            f = mul(f, f)
        return v

    sigma = [0]*(limit+1)
    for i in range(1, limit+1):
        for j in range(i, limit+1, i):
            sigma[j] += i**3
    e = Poly([1]+[240*x for x in sigma[1:]])
    a = [0]*(limit+1)
    i = 0
    while i*(i+1)//2 <= limit:
        a[i*(i+1)//2] = (-1)**i*(2*i+1)
        i += 1
    delta = mul(Poly([0, 1]), power(Poly(a), 8))
    return [mul(power(delta, j), power(e, k//4-3*j)) for j in range(1, k//12+1)]


def hecke(k, primes):
    d = k//12
    fs = forms(k, d*max(primes))
    basis = Matrix([[f[i] for f in fs] for i in range(1, d+1)])
    require(basis.det() == 1, "triangular basis")
    inv = basis.inv(integer=True)
    return {p: inv*Matrix([[f[p*i]+(p**(k-1)*f[i//p] if i % p == 0 else 0)
                            for f in fs] for i in range(1, d+1)]) for p in primes}


def gram(operators):
    d = len(operators)
    return Matrix([[sum((v*w).entries()[::d+1]) for v in operators] for w in operators])


def certify(k, exponent, rows, primes):
    d = k//12
    hecke_ops = hecke(k, [2, 3, 5])
    t = hecke_ops[2]
    identity = Matrix([[int(i == j) for j in range(d)] for i in range(d)])
    operators = [identity, t, hecke_ops[3], t*t-2**(k-1)*identity, hecke_ops[5]][:d]
    coordinates = RationalMatrix(rows)/exponent
    require(coordinates.inv().numer_denom()[1] == 1, "lattice containment")
    require(coordinates.numer_denom()[1] == exponent, "exponent")
    for row in rows:
        element = sum((x*a for x, a in zip(row, operators)), 0*identity)
        polynomial = (RationalMatrix(element)/exponent).charpoly()
        require(all(c.denominator == 1 for c in polynomial.coeffs()), "integrality")
    g = gram(operators)
    disc = coordinates.det()**2*g.det()
    require(len(primes) == len(set(primes)) and disc == prod(primes), "discriminant")
    require(all(fmpz(p).is_prime() for p in primes), "prime factors")
    minors = [Matrix([r[:i] for r in g.tolist()[:i]]).det() for i in range(1, d+1)]
    require(min(minors) > 0, "positive trace form")
    bounds = []
    for m in range(isqrt(d)+1, d+1):
        numerator = d*int(minors[m-1])
        denominator = (d//2)*(d-d//2)*int(minors[m-2])
        require(numerator > exponent**2*denominator, ("room for a projector", m))
        bounds.append(isqrt(numerator//denominator))
    return min(bounds)


def check_transitions(ops):
    for p, op in ops.items():
        for i, row in enumerate(op.tolist(), 1):
            for j, x in enumerate(row, 1):
                cost = 4*(2*i-j)-1 if p == 2 else 12*(i-j)
                require(not x or valuation(x) >= cost, ("transition", p, i, j))
                if p == 2:
                    require(x % 2 == int(j == 2*i), ("halving", i, j))
                elif i >= j:
                    require(x % 2 == 0, ("strict lowering", p, i, j))


def slope_line(t):
    """Compute a large power on the 16^j lattice from M4, then undo the scaling."""
    d = t.nrows()
    bits = 4*d+8
    modulus = 1 << bits
    rows = []
    for i, row in enumerate(t.tolist()):
        output = []
        for j, x in enumerate(row):
            a, rem = divmod(int(x) << (4*j+4*d), 1 << (4*i+4*d+3))
            require(rem == 0 and a % 2 == int(i == j == 0), "scaled M4 action")
            output.append(a % modulus)
        rows.append(output)
    power = Matrix(rows)
    for _ in range(bits.bit_length()):
        power = Matrix([[int(x) % modulus for x in row] for row in (power*power).tolist()])
    # The unit eigenvalue contributes an odd scalar. Other summands vanish.
    costs = [(4*(j-i)-valuation(x), i+1, j+1)
             for i, row in enumerate(power.tolist()) for j, x in enumerate(row) if x]
    ell = d.bit_length()-1
    require(max(c for c, _, _ in costs) == 3*ell, "slope denominator")
    require((3*ell, 1, 1 << ell) in costs, "sharp column")
    return 3*ell


def spread(i):
    return sum(((i >> j) & 1) << (2*j) for j in range(i.bit_length()))


def controls():
    e, rows, primes = LATTICES[64]
    bad = [row[:] for row in rows]
    bad[0][-1] += 1
    for args in ((64, e, bad, primes), (64, e, rows, primes+[677]),
                 (64, e, rows, [prod(primes)])):
        try:
            certify(*args)
        except ArithmeticError:
            continue
        raise ArithmeticError("accepted false lattice certificate")
    # Maximal binary height model at the boundary t=1 in the transfer estimate.
    for i in range(80):
        for j in range(80):
            b = 1+2*spread(i)+4*spread(j)
            require(1+4*spread(2*(i+j)+1) <= 36*b-31, "binary cost")
    # A split rank-two order with P=T/8. Its Gram bound holds with equality.
    g = gram([Matrix([[1, 0], [0, 1]]), Matrix([[0, 0], [1, 8]])])
    require(g.det() == 64 and 2*g.det() == 8**2*g[0, 0], "split control")


def main():
    controls()
    for k, data in LATTICES.items():
        print(f"k={k}: upper {data[0]}, lower at least {certify(k, *data)}")
    for k in sorted(set(range(12, 132, 4)) | {256, 512, 1024}):
        ops = hecke(k, [2, 3, 5])
        check_transitions(ops)
        c = slope_line(ops[2])
        if k & (k-1) == 0:
            print(f"k={k}: exact local denominator 2^{c}")
    print("All 33 weights passed the matrix controls.")


if __name__ == "__main__":
    main()
