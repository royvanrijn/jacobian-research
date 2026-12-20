#!/usr/bin/env python3
"""Compare the full squarefree raises of 431 at 13 and 37, without tables.

Use Python 3.12 and PARI/GP. The manuscript explains why saturation at
half the selected homology dimension certifies the entire local algebra.
"""

import subprocess
from itertools import combinations

from check_7223_symbols import Composite
from check_59471_symbols import (
    Manin,
    add,
    divide,
    flat,
    mul,
    primary,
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


if __name__ == "__main__":
    field()
    for q in (0, 13, 37):
        calculate(q)
