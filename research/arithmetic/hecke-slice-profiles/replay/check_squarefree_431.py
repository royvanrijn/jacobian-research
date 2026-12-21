#!/usr/bin/env python3
"""Compare old and new quotients above 431, without tables.

Use Python 3.12 and PARI/GP. The manuscript explains why saturation at
half the selected homology dimension certifies the entire local algebra.
"""

import subprocess
from itertools import combinations, product

from check_7223_symbols import Composite
from check_59471_symbols import (
    Manin,
    add,
    divide,
    echelon,
    flat,
    mul,
    primary,
    rank,
    restrict,
    shift,
)


def field():
    gp = r"""
K = nfinit(x^3-x-8);
H = bnfinit(nfsplitting(K.pol));
if(!bnfcertify(H) || H.no!=7 || #idealprimedec(H,37)!=3 || #idealprimedec(H,9421)!=3,error("sextic"));
for(i=1,2,l=[3,11][i];if(kronecker(-1,l)!=-1 || kronecker(-37,l)!=-1,error("norm symbols")));
print([K.disc,#polrootspadic(K.pol,2,70)]);
forprime(l=3,11,print([l,vecsort(apply(a->a.f,idealprimedec(K,l)))]))
for(i=1,2,q=[13,37][i];print([q,q%8,kronecker(431,q),vecsort(apply(a->a.f,idealprimedec(K,q)))]))
for(i=1,3,q=[17,23,41][i];print([q,vecsort(apply(a->a.f,idealprimedec(K,q)))]))
"""
    res = subprocess.run(
        ["gp", "-fq"], input=gp, text=True, capture_output=True, check=True
    )
    assert not res.stderr, res.stderr
    assert res.stdout.splitlines() == [
        "[-431, 3]",
        "[3, [3]]",
        "[5, [3]]",
        "[7, [1, 2]]",
        "[11, [3]]",
        "[13, 5, -1, [1, 2]]",
        "[37, 5, -1, [1, 2]]",
        "[17, [1, 2]]",
        "[23, [3]]",
        "[41, [1, 1, 1]]",
    ]


def basis(matrices):
    keep, pivots = [], {}
    for M in matrices:
        w = divide(pivots, flat(M))[0]
        if w:
            pivots[w.bit_length()] = (w, 0)
            keep.append(M)
    return keep


def profile(ops, size, *, expected_type=None, powers=None):
    """Build the whole algebra, then take powers of its augmentation ideal."""
    for a, b in combinations(ops, 2):
        assert mul(a, b) == mul(b, a)
    for a in ops:
        b = a
        for _ in range(size.bit_length()):
            b = mul(b, b)
        assert not any(b)
    algebra = [[1 << i for i in range(size)]]

    def times_generators(space):
        return [mul(a, b) for a in space for b in ops]

    while True:
        enlarged = basis(algebra + times_generators(algebra))
        if len(enlarged) == len(algebra):
            break
        algebra = enlarged
    assert len(algebra) * 2 == size
    if expected_type is not None:
        # Stack all radical products for each basis element. The kernel
        # of this one linear map is the simultaneous annihilator.
        columns = ([row for g in ops for row in mul(a, g)] for a in algebra)
        socle = len(algebra) - len(basis(columns))
        print("Full socle dimension", socle)
        assert socle == expected_type
    hilbert = []
    while algebra:
        if powers is not None:
            powers.append(algebra)
        smaller = basis(times_generators(algebra))
        assert len(smaller) < len(algebra)
        hilbert.append(len(algebra) - len(smaller))
        algebra = smaller
    return hilbert


def probe_15947(matrices, powers):
    """Test the two possible cubic answers at the first step of the tower."""
    assert [len(S) for S in powers] == [24, 23, 19, 13, 7, 2]

    def inside(x, i):
        S = powers[i]
        return len(basis(S + [x])) == len(S)

    w = matrices[37]
    d = add(matrices[11], matrices[3])
    square = mul(matrices[7], matrices[7])
    assert inside(d, 2) and not inside(d, 3)
    assert inside(add(d, square), 3)
    product = mul(w, d)
    assert inside(product, 3) and not inside(product, 4)
    assert inside(add(product, mul(w, square)), 4)
    print("15947: T11-T3 = T7^2 in degree two, (U37+1)(T11-T3) nonzero in degree three")


def calculate(q):
    M = Composite(431, q) if q else Manin(431)
    selected = [1 << i for i in range(len(M.free))]
    dims = [len(selected)]
    matrices = {}
    for l in (3, 5):
        a = restrict(shift(M.hecke(l)), selected)
        sub = primary(a)
        selected = mul(selected, sub)
        dims.append(len(selected))
        matrices = {j: restrict(b, sub) for j, b in matrices.items()}
        matrices[l] = restrict(a, sub)
    assert dims == {0: [73, 8, 8], 13: [1009, 36, 32], 37: [2737, 124, 48]}[q]
    for l in [7, 2, 11, q] if q else [7, 2, 11, 13, 37]:
        a = restrict(M.hecke(l), selected)
        matrices[l] = shift(a) if l in (2, 11, q) else a
    powers = [] if q == 37 else None
    hilbert = profile(list(matrices.values()), len(selected), expected_type=3, powers=powers)
    if q == 37:
        probe_15947(matrices, powers)
    if not q:
        assert matrices[13] == matrices[37] and any(matrices[13])
    a = matrices[3]
    square = any(mul(a, a))
    print(
        "q =",
        q or "base",
        "dimensions",
        dims,
        "Hilbert",
        hilbert,
        "length",
        sum(hilbert),
        "(T3+1)^2 nonzero",
        square,
    )
    assert square == (q == 37)
    assert hilbert == {0: [1, 3], 13: [1, 4, 4, 3, 3, 1], 37: [1, 4, 6, 6, 5, 2]}[q]


def mixed_cuts(algebra, pairs, matrices):
    """Check both orders of the old, new and fixed-sign cuts at 39221.

    The generators of Ann(delta) come from linear algebra on symbols.
    Identification with the inertia ideals is a theorem, not an input here.
    """
    assert len(pairs) == 2
    width = len(algebra[0])**2

    def ideal(x):
        return [flat(mul(x, a)) for a in algebra]

    for left, right in product(*pairs):
        x, y = left
        z, w = right
        assert not any(mul(x, y)) and not any(mul(z, w))
        X, Z = ideal(x), ideal(z)
        dim = len(algebra) - rank(X + Z)
        # Exactness at each prime after imposing the other condition.
        for I, a, b in ((X, z, w), (Z, x, y)):
            assert rank(I + ideal(a)) + rank(I + ideal(b)) == len(algebra) + rank(I)
        # Compare the product ideal with the joint kernel on the full ring.
        joint = len(algebra) - rank([a | (b << width) for a, b in zip(X, Z, strict=True)])
        assert rank(ideal(mul(y, w))) == joint == dim
        # P12.a. Test the symbol module separately from the regular algebra.
        h = len(algebra[0])
        assert h - rank(x + z) == 2 * dim
        for image, a, b in ((x, z, w), (z, x, y)):
            assert rank(image + a) + rank(image + b) == h + rank(image)
    print("PASS nine mixed cuts in both orders on the ring and symbols")

    # Retain the good shifts and both complementary equations at each
    # added prime. Check the dimensions on forgetting either or both roots.
    assert sorted(matrices) == [2, 3, 5, 7, 13]
    common = [v for (b, delta), *_ in pairs for v in b + delta]
    for omitted in ((), (7,), (13,), (7, 13)):
        rels = common + [v for p, op in matrices.items() if p not in omitted for v in op]
        assert h - rank(rels) == 4 * 2**len(omitted)
        # Test each radical layer, including the first vanishing power.
        power = [1 << i for i in range(h)]
        dims = [h - rank(rels)]
        for _ in range(len(omitted) + 1):
            power = [v for p in omitted for v in mul(matrices[p], power)]
            dims.append(rank(rels + power) - rank(rels))
        assert dims == ([4, 0], [8, 4, 0], [16, 12, 4, 0])[len(omitted)]
        print("Omitted", omitted, "dimensions of radical powers", dims)



def new_quotients(matrices, primes, dimensions, types, generators):
    """Quotient the full regular algebra by the indicated U_q^2 - 1.

    Reduce each column separately modulo the ideal. The rank of the
    stacked maps from A to copies of A/I is dim A/I minus its type.
    Also compute the number of generators of Ann(U_q^2 - 1) in A.
    """
    shifts = list(matrices.values())
    size = len(shifts[0])
    powers = []
    profile(shifts, size, powers=powers)
    algebra = powers[0]
    width = size**2
    squares = {q: mul(matrices[q], matrices[q]) for q in primes}
    pairs = []
    for q, delta in squares.items():
        images = [flat(mul(delta, a)) for a in algebra]
        relations = echelon(images)[1]
        kernel = []
        for mask in relations:
            a = [0] * size
            for i, b in enumerate(algebra):
                if mask >> i & 1:
                    a = add(a, b)
            assert not any(mul(delta, a))
            kernel.append(a)
        assert len(basis(kernel)) == len(kernel)
        radical_times_kernel = basis([mul(a, b) for a in kernel for b in shifts])
        count = len(kernel) - len(radical_times_kernel)
        assert count == generators
        print("q, rank on symbols, rank on algebra, annihilator generators",
              q, rank(delta), len(algebra) - len(kernel), count)
        assert rank(delta) == 2 * (len(algebra) - len(kernel))
        if count == 1:
            pivots = echelon([flat(a) for a in radical_times_kernel])[0]
            b = next(a for a in kernel if divide(pivots, flat(a))[0])
            v = matrices[q]  # U_q + 1 in the special fibre
            pairs.append(((b, delta), (delta, b), (v, mul(b, v))))
    if pairs:
        mixed_cuts(algebra, pairs, matrices)
    for mask in range(1 << len(primes)):
        subset = [q for i, q in enumerate(primes) if mask >> i & 1]
        ideal, _ = echelon([flat(mul(squares[q], a)) for q in subset for a in algebra])
        dim = len(algebra) - len(ideal)
        stacked = [
            sum(divide(ideal, flat(mul(a, g)))[0] << (j * width)
                for j, g in enumerate(shifts))
            for a in algebra
        ]
        socle = dim - rank(stacked)
        print("New at", subset, "dimension", dim, "type", socle)
        assert (dim, socle) == (dimensions[mask], types[mask])


def boundary(primes):
    """Transvections at 7 and 13, scalar Frobenius at 41."""
    M = Composite(431, *primes)
    selected = [1 << i for i in range(len(M.free))]
    dims = [len(selected)]
    matrices = {}
    for p in (3, 5):
        a = restrict(shift(M.hecke(p)), selected)
        sub = primary(a)
        selected = mul(selected, sub)
        dims.append(len(selected))
        matrices = {j: restrict(b, sub) for j, b in matrices.items()}
        matrices[p] = restrict(a, sub)
    print("Level", M.N, "relative symbols and primary dimensions", dims)
    for p in ([2, 7, 13] if primes == (7, 13) else [2, 7, 13, 17, 23, 41]):
        a = restrict(M.hecke(p), selected)
        matrices[p] = shift(a) if p in primes or p in (2, 23) else a
    if primes == (7, 13):
        assert dims == [8065, 376, 128]
        new_quotients(matrices, primes, [64, 32, 32, 16], [3, 3, 3, 3], 1)
    else:
        assert primes == (41,) and dims == [3025, 136, 104]
        new_quotients(matrices, primes, [52, 44], [3, 9], 3)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    field()
    for q in (0, 13, 37):
        calculate(q)
    boundary((41,))
    boundary((7, 13))
