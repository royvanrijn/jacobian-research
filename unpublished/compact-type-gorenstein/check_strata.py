"""Second arithmetic check of Proposition 5, using open rational strata.

Run with CPython 3.12.3, no dependencies. See README for the character
calculation. No data or routines are imported from check_dimensions.py.
"""
from collections import Counter
from functools import cache
from itertools import combinations
from math import comb, factorial, prod


def partitions(n, maximum=None):
    """Integer partitions, retaining the number of labelled realizations."""
    if not n:
        yield ()
        return
    for part in range(min(n, maximum or n), 0, -1):
        for rest in partitions(n-part, part):
            yield (part,) + rest


def labelled(parts):
    denominator = prod(factorial(i) for i in parts)
    denominator *= prod(factorial(m) for m in Counter(parts).values())
    return factorial(sum(parts)) // denominator


def falling(z, n):
    return prod(z-i for i in range(n))


def constant_terms(roots):
    """Multiplicity of the trivial representation in powers of the standard."""
    weights = Counter({(0, 0): 1})
    for a, b in roots:
        old = weights.copy()
        for (i, j), c in old.items():
            weights[i-a, j-b] -= c
    for k in range(8):
        yield weights[0, 0]
        updated = Counter()
        for (i, j), c in weights.items():
            for a, b in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
                updated[i+a, j+b] += c
        weights = updated


PRODUCT = tuple(constant_terms([(2, 0), (0, 2)]))
SYMPLECTIC = tuple(constant_terms([(2, 0), (0, 2), (1, -1), (1, 1)]))


def evaluate(x):
    @cache
    def arm(n):
        # A singleton or Mbar_0,n+1 stratified by the root component.
        if n == 1:
            return 1
        return sum(forest(parts) * falling(x-2, len(parts)-2)
                   for parts in partitions(n) if len(parts) >= 2)

    def forest(parts):
        return labelled(parts) * prod(arm(i) for i in parts)

    def configurations(n, z, multiplicities):
        # Expand (z+u)_r directly by choosing positions occupied by u.
        total = 0
        for parts in partitions(n):
            positions = range(len(parts))
            for k in range(0, len(parts)+1, 2):
                c = sum(prod(z-i for i in positions if i not in chosen)
                        for chosen in combinations(positions, k))
                total += forest(parts) * c * x**(k//2) * multiplicities[k]
        return total

    m = [1] + [arm(k+1) for k in range(1, 8)]
    trace = sum(forest(parts) * falling(x, len(parts)-1)
                for parts in partitions(7))
    ordered = sum(comb(7, k) * m[k] * configurations(7-k, 2*x, PRODUCT)
                  for k in range(8))
    a = configurations(7, 1+x, SYMPLECTIC)
    split = configurations(7, 1+x, PRODUCT)
    swap = configurations(7, 1+x, (1,) + (0,)*7)
    assert (ordered + trace) % 2 == (split + swap) % 2 == 0
    boundary = (ordered + trace - split - swap) // 2
    return trace, m[7], ordered, a, (split+swap)//2, a+boundary, (1+x)*a+boundary


def interpolate(values):
    """Recover ordinary coefficients via successive forward differences."""
    basis = [1]
    result = [0]*len(values)
    while values:
        c, remainder = divmod(values[0], factorial(len(basis)-1))
        assert not remainder
        for i, b in enumerate(basis):
            result[i] += c*b
        values = [b-a for a, b in zip(values, values[1:])]
        basis = [a-(len(basis)-1)*b for a, b in zip([0]+basis, basis+[0])]
    return tuple(result)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    samples = [evaluate(x) for x in range(10)]
    rows = [interpolate(column) for column in zip(*samples)]
    for name, row, bound in zip(
            ("trace", "bridge", "ordered", "a", "h", "restriction", "rank"),
            rows, (6, 6, 7, 7, 7, 7, 8), strict=True):
        assert not any(row[bound+1:])
        print(name, row[:bound+1])
    assert rows[0][:7] == (1, 105, 1024, 2065, 1024, 105, 1)
    assert tuple(row[4] for row in rows) == (1024, 3292, 90640, 7275, 8052, 45055, 52330)
    assert rows[-1][:9] == (1, 191, 4610, 28606, 52330, 28606, 4610, 191, 1)
