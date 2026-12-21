"""Finite checks for the residue-field resolutions, with Sage 10.9.

Run sage -python check_hecke_betti.py. Use actual relative symbols at 212651
and 5603. For the new image at 5603 use the integral new quotient lemma.
Test the prime normal forms at depths 2 to 5 directly from the presentation.
Test both the residue field and the dual on P10 parameter quotients and
on the three symbol tables. No Poincare-series identity enters the construction of the free covers.
"""
from sage.all import GF, PolynomialRing, identity_matrix

from check_354871_symbols import packed, primary, reduced, restr, unpack
from check_59471_symbols import Manin, apply, divide, echelon, mul, shift
from check_squarefree_431 import Composite, flat, profile
from check_squarefree_431 import primary as binary_primary
from check_squarefree_431 import restrict


def icosahedral():
    M = Manin(212651)
    n = len(M.free)

    def full(p):
        return packed(M.hecke(p) if p else M.fricke(), n)

    B = primary(full(3) + 1)
    assert (n, B.nrows()) == (35443, 58)
    d = restr(full(5), B)
    B = reduced(primary(d**2 + d + 1) * B)
    assert B.nrows() == 32
    I = identity_matrix(GF(2), 32)
    U = restr(full(0), B) + I
    t = restr(full(5), B)
    a = t**4
    V = [I, restr(full(2), B) + I, restr(full(3), B) + I, t + a]
    assert a*a + a + I == 0 and U*U == 0
    assert all(v*v == 0 for v in V[1:])
    assert all(x*y == y*x for x in [a, U]+V for y in [a, U]+V)
    return [unpack(x*y*z) for x in [I, U] for y in V for z in [I, a]]


def raised():
    M = Composite(431, 13)
    B = [1 << i for i in range(len(M.free))]
    for p in (3, 5):
        B = mul(B, binary_primary(restrict(shift(M.hecke(p)), B)))
    assert len(B) == 32
    ops = [restrict(M.hecke(p), B) for p in (3, 5, 7, 2, 11, 13)]
    ops = [a if i == 2 else shift(a) for i, a in enumerate(ops)]
    powers = []
    profile(ops, 32, powers=powers)
    return powers[0], mul(ops[-1], ops[-1])


def regular(basis, ideal):
    """Multiplication tables on the quotient. Keep scalar coordinates first."""
    assert not echelon([flat(a) for a in basis])[1]
    pivots = echelon([flat(z) for z in ideal])[0]

    def reduce(a):
        return divide(pivots, flat(a))[0]

    keep, cols = [], {}
    for a in basis:
        x = divide(cols, reduce(a))[0]
        if x:
            cols[x.bit_length()] = (x, 0)
            keep.append(a)
    piv = echelon([reduce(a) for a in keep])[0]

    def coords(x):
        r, y = divide(piv, reduce(x))
        assert not r
        return y

    table = [[coords(mul(a, b)) for b in keep] for a in keep]
    assert table[0] == [1 << i for i in range(len(table))]
    return table


def betti(table, f, steps, *, dual=False):
    """Iterate minimal free covers using binary coordinates, [k:F2] = f."""
    n = len(table)
    mask = (1 << n) - 1
    assert all((v >> f) << f == v for row in table[f:] for v in row)

    def times(a, x):
        y = 0
        while x:
            offset = ((x & -x).bit_length() - 1) // n * n
            block = (x >> offset) & mask
            y ^= apply(a, block) << offset
            x ^= block << offset
        return y

    if dual:
        # The F2-dual is the k-dual via the field trace. Only its initial
        # cover uses transposes. All ensuing kernels sit in free modules.
        action = [[sum(((a[j] >> i) & 1) << j for j in range(n))
                   for i in range(n)] for a in table]
        kernel = [1 << i for i in range(n)]
        ranks = []
    else:
        action = table
        kernel = [1 << i for i in range(f, n)]  # augmentation kernel
        ranks = [1]
    while len(ranks) <= steps:
        span, lifts = {}, []

        def insert(x):
            r = divide(span, x)[0]
            if r:
                span[r.bit_length()] = (r, 0)
            return bool(r)

        for a in action[f:]:
            for x in kernel:
                insert(times(a, x))
        for x in kernel:
            if insert(x):
                lifts.append(x)
                for a in action[1:f]:
                    assert insert(times(a, x))
        assert len(span) == len(kernel)
        columns = [times(a, x) for x in lifts for a in action]
        action = table
        image, syzygies = echelon(columns)
        assert len(image) == len(kernel)
        kernel = syzygies
        ranks.append(len(lifts))
    return ranks


def check_dual(table, f):
    ranks = betti(table, f, 4, dual=True)
    print("dual Betti", ranks, flush=True)
    assert ranks == [3, 8, 24, 72, 216]


def check_parameters():
    """Cut the dyadic matrix ring at t = H21 - J12 = 0, x^i = y^j = 0."""
    P = PolynomialRing(GF(2), names=("a", "b", "c", "x", "y"))
    a, b, c, x, y = P.gens()
    columns = [(a, c), (x, a), (b, y), (c, b)]
    minors = [u*t - v*s for i, (u, v) in enumerate(columns)
              for s, t in columns[i+1:]]
    for i, j, expected in [(1, 1, [1, 3, 9, 27, 81]),
                            (2, 1, [1, 4, 13, 40, 121]),
                            (2, 2, [1, 5, 18, 58, 179])]:
        ideal = P.ideal(minors + [x**i, y**j])
        basis = list(ideal.normal_basis())
        basis.remove(P.one())
        basis.insert(0, P.one())
        assert len(basis) == 4*i*j

        def coords(v):
            w = ideal.reduce(v)
            return sum(int(w.monomial_coefficient(m)) << j0
                       for j0, m in enumerate(basis))

        table = [[coords(u*v) for v in basis] for u in basis]
        assert table[0] == [1 << j0 for j0 in range(len(basis))]
        ranks = betti(table, 1, 4)
        print("dyadic cut", (i, j), "Betti", ranks, flush=True)
        assert ranks == expected
        check_dual(table, 1)


def check_prime_depth(r):
    """Check the trivial extension series on the model in Theorem 5.2."""
    # Monomials in x, u, z. A product outside this list is zero.
    basis = ([(i, 0, 0) for i in range(r)]
             + [(i, 1, 0) for i in range(r - 1)] + [(0, 0, 1)])
    bit = {m: 1 << i for i, m in enumerate(basis)}
    table = [[bit.get((a+i, b+j, c+k), 0) for i, j, k in basis]
             for a, b, c in basis]
    ranks = betti(table, 1, 5)
    # P_A = P_S + z P_M P_A with P_S = 1/(1-z), P_M = 2 P_S.
    for i, rank in enumerate(ranks):
        assert rank == 1 + 2 * sum(ranks[:i]) == 3**i
    print("prime model depth", r, "Betti", ranks, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_parameters()
    for r in range(2, 6):
        check_prime_depth(r)
    full, delta = raised()
    base = icosahedral()
    for name, basis, ideal, f in [
        ("212651", base, [], 2),
        ("5603 full", full, [], 1),
        ("5603 new", full, [mul(delta, a) for a in full], 1),
    ]:
        table = regular(basis, ideal)
        b = betti(table, f, 4)
        print(name, "length", len(table)//f, "Betti", b, flush=True)
        assert b == [1, 4, 13, 40, 121]
        check_dual(table, f)
