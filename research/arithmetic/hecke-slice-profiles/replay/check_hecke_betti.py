"""Finite checks for the residue-field resolutions, with Sage 10.9.

Run sage -python check_hecke_betti.py. Use actual relative symbols at 212651
and 5603. For the new image at 5603 use the integral new quotient lemma.
No Poincare-series identity enters the construction of the free covers.
"""
from sage.all import GF, identity_matrix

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


def betti(table, f, steps):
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

    kernel = [1 << i for i in range(f, n)]  # augmentation kernel
    ranks = [1]
    for _ in range(steps):
        span, lifts = {}, []

        def insert(x):
            r = divide(span, x)[0]
            if r:
                span[r.bit_length()] = (r, 0)
            return bool(r)

        for a in table[f:]:
            for x in kernel:
                insert(times(a, x))
        for x in kernel:
            if insert(x):
                lifts.append(x)
                for a in table[1:f]:
                    assert insert(times(a, x))
        assert len(span) == len(kernel)
        columns = [times(a, x) for x in lifts for a in table]
        image, syzygies = echelon(columns)
        assert len(image) == len(kernel)
        kernel = syzygies
        ranks.append(len(lifts))
    return ranks


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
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
