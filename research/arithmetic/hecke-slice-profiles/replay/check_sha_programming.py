"""Direct counts for HECKE_SHA_PROGRAMMING.md. Run from the root with sage -python."""
from itertools import combinations, product
from math import prod
from pathlib import Path
import sys

from sage.all import ZZ

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'combinatorics/replay'))
from check_pfaffian_coefficients import counts

# q, coefficients for b=73,181,193 in the order of the three target bits.
STAR = (
    (2963, (0, 80, 112)),
    (71, (-32, 0, -40)),
    (3779, (-80, -40, 0)),
    (19219, (-16, 280, 1512)),
    (2879, (-8, 32, -112)),
    (787, (40, 272, -56)),
    (419, (-56, -8, 16)),
    (2039, (8, -8, -24)),
)
# q, coefficients for b=193,317 in lexicographic order of the two exponents.
GRID = (
    (787, (-56, -56)),
    (271, (-56, 48)),
    (71, (-40, -32)),
    (2843, (-80, -8)),
    (2879, (-112, -16)),
    (5419, (368, -32)),
    (8563, (160, -8)),
    (19927, (32, 48)),
    (1567, (32, -96)),
)
# fixed triple with last vertex matched to q, then q, c, valuation minus two
LEVELS = (
    ((13, 137, 181), ((367, 8, 1), (487, -208, 2), (47, 32, 3),
                      (6607, -320, 4), (6011, -128, 5))),
    ((13, 317, 89), ((7451, 512, 7),)),
)


def run():
    edges = {}
    predicted = {}

    def add(pool, guard, q):
        assert len(set((*pool, guard, q))) == len(pool) + 2
        for p in (*pool, guard, q):
            assert p % 4 == (3 if p == q else 1)
            assert ZZ(p).is_prime(proof=True) and ZZ(p).kronecker(431) == -1
        for a, b in combinations((*pool, guard, q), 2):
            # For a star the edges among leaves are immaterial.
            if b in pool and a != pool[0]:
                continue
            n = a*b if b == q else 3*a*b
            bit = int(a == guard and b == q)
            assert edges.setdefault(n, bit) == bit

    for q, row in STAR:
        add((13, 73, 181, 193), 137, q)
        for b, c in zip((73, 181, 193), row, strict=True):
            predicted[13*137*b*q] = c
    for q, row in GRID:
        add((13, 193, 317), 137, q)
        for b, c in zip((193, 317), row, strict=True):
            assert predicted.setdefault(13*137*b*q, c) == c
    for triple, cases in LEVELS:
        for q, c, r in cases:
            add(triple[:2], triple[2], q)
            predicted[prod(triple)*q] = c

    values = counts(set(edges) | set(predicted))
    for n, bit in edges.items():
        assert values[n] % 4 == 2*bit
    for n, c in predicted.items():
        assert values[n] == c and c % 8 == 0
    for (q, row), bits in zip(STAR, product(range(2), repeat=3), strict=True):
        assert tuple(c//8 % 2 for c in row) == bits
        print(q, row, bits)
    for (q, row), exponents in zip(GRID, product(range(1, 4), repeat=2), strict=True):
        assert tuple(ZZ(c).valuation(2)-2 for c in row) == exponents
        print(q, row, exponents)
    for triple, cases in LEVELS:
        for q, c, r in cases:
            n = prod(triple)*q
            assert values[n] % (1 << (r+3)) == 1 << (r+2)
            print(n, c, r)
    print(len(edges), "edge tests,", len(predicted), "four-prime counts, maximum", max(values))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run()
