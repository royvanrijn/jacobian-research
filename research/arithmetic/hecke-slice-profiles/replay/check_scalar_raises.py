#!/usr/bin/env python3
"""Check the two scalar local reductions and the single raises 431*41, 431*61.

Python 3.12. The two-prime global assertion is by proof, not a symbol run.
"""

from itertools import combinations_with_replacement, product
from math import isqrt

from check_59471_symbols import mul, primary, rank, restrict, shift
from check_7223_symbols import Composite
from check_squarefree_431 import new_quotients


def scalar_primes():
    scalars = {}
    for q in range(3, 62, 2):
        if any(q % p == 0 for p in range(2, isqrt(q) + 1)):
            continue
        roots = [i for i in range(q) if (i**3 - i - 8) % q == 0]
        if len(roots) == 3:
            scalars[q] = roots
    assert scalars == {41: [7, 11, 23], 61: [12, 19, 30]}
    print("Scalar primes through 61", scalars)


def local():
    # Before adjoining v with v^2=c, impose y=z=b and t=c.
    # Columns of [P M] written as pairs of linear forms, here monomials.
    columns = ["ac", "ba", "xb", "bX"]  # X denotes x+c
    variables = "abcx"
    quadrics = ["".join(w) for w in combinations_with_replacement(variables, 2)]

    def bit(monomial):
        return 1 << quadrics.index("".join(sorted(monomial)))

    def times(s, t):
        value = 0
        for i, j in product(s.replace("X", "xc"), t.replace("X", "xc")):
            value ^= bit(i + j)
        return value

    rels = [bit("c" + w) for w in "abc"]
    for i, (s, t) in enumerate(columns):
        for u, v in columns[:i]:
            rels.append(times(s, v) ^ times(t, u))
    assert rank(rels) == 9
    top = bit("ab")
    assert rank(rels + [top]) == 10
    gram = [sum((rank(rels + [bit(i + j)]) - 9) << j0
                for j0, j in enumerate(variables)) for i in variables]
    assert rank(gram) == 4 and gram == [2, 9, 8, 14]
    # All cubics vanish since every quadratic is a multiple of ab, and
    # a^2=b^2=0. Killing c kills all quadrics but no other linear form.
    assert rank(rels + [bit("aa"), bit("bb")]) == 9
    assert rank(rels + [bit("c" + i) for i in variables]) == 10
    print("Full pairing rows (binary masks)", gram, "rank", rank(gram))


def symbols(q, expected):
    space = Composite(431, q)
    selected = [1 << i for i in range(len(space.free))]
    dims = [len(selected)]
    matrices = {}
    for p in (3, 5):
        h = restrict(shift(space.hecke(p)), selected)
        sub = primary(h)
        selected = mul(selected, sub)
        dims.append(len(selected))
        matrices = {j: restrict(b, sub) for j, b in matrices.items()}
        matrices[p] = restrict(h, sub)
    print(space.N, "relative symbols and primary dimensions", dims)
    assert dims == expected
    for p in [2, 7, 13, 17, 23, q]:
        a = restrict(space.hecke(p), selected)
        matrices[p] = shift(a) if p in (2, 23, q) else a
    size = len(selected) // 2
    new_quotients(matrices, [q], [size, size - 8], [3, 9], 3)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    scalar_primes()
    local()
    symbols(41, [3025, 136, 104])
    symbols(61, [4465, 144, 112])
