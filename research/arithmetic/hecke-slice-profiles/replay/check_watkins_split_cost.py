"""Finite Kummer controls for (S) in HECKE_WATKINS_WILD_TWO.md.

This tests the cost table given the projected tangent. It does not derive
that tangent or the integral conormal index from points.
"""

from collections import Counter
from itertools import product


def square_class(x):
    """High bit is valuation parity, low bits encode odd units 1,3,5,7."""
    if not x:
        raise ValueError("zero has no square class")
    j = (x & -x).bit_length() - 1
    return 4 * (j % 2) + ((x >> j) % 8) // 2


def kummer(t, k, u, v):
    # Multiply all x differences by the square 4 and use x = j/4.
    roots = (0, 4 * (2 ** (t + k)) * u, 4 * (2 ** k) * v)
    classes = {(0, 0, 0)}
    for j in range(-512, 513):
        diffs = [j - r for r in roots]
        row = [square_class(x) if x else 0 for x in diffs]
        norm = row[0] ^ row[1] ^ row[2]
        if 0 in diffs:
            row[diffs.index(0)] = norm  # product of the other slots
        elif norm:
            continue  # no square ordinate
        classes.add(tuple(row))
    if len(classes) != 8:
        raise AssertionError((t, k, u, v, classes))
    return classes


def check():
    for a, b in product(range(1, 17), repeat=2):
        if square_class(a * b) != (square_class(a) ^ square_class(b)):
            raise AssertionError((a, b))
    counts = Counter()
    for t, k, u, v in product((2, 3), (0, 1), range(1, 8, 2), range(1, 8, 2)):
        classes = kummer(t, k, u, v)
        if t == 2:
            size = len({(a // 4, b // 4) for a, b, c in classes})
            expected = 5 if k else 3 + ((v, u * v % 4) in [(7, 1), (3, 3)])
        else:
            size = len({min(c, c ^ square_class(-1)) for a, b, c in classes})
            expected = 4 if k or v != 7 else 3
        if size != 2 ** (expected - 3):
            raise AssertionError((t, k, u, v, size, classes))
        counts[t, k, expected] += 1
    print(sorted(counts.items()))


if __name__ == "__main__":
    check()
