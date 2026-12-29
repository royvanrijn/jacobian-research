#!/usr/bin/env python3
"""Finite matrix checks of (3), (4), (6) in ZERO_WATSON_EULER.md over F_2.

Reduce the morphism complexes modulo G. A loop D becomes s^2 and s^3
vanishes, so a path has length 0, 1 or 2. Vertex data are (colour, u, q)
and arrows are (source, target, path length). No tangle realization is
assumed or tested.
"""
from collections import Counter


def require(ok, message):
    if not ok:
        raise ValueError(message)


def arc(colour):
    return [(colour, 0, 0)], []


def special(n):
    require(n >= 1, "positive half-length required")
    width = 2 * n + 2
    vertices, arrows = [], []
    for row in range(2):
        u, q = -n - 1 + row, -2 * n - 1 + 2 * row
        for col in range(width):
            vertices.append((int(0 < col < width - 1), u, q))
            if col < width - 1:
                length = 1 if col in (0, width - 2) else 2
                arrows.append((len(vertices) - 1, len(vertices), length))
                u, q = u + 1, q + length
    arrows.extend([(0, width, 2), (width - 1, 2 * width - 1, 2)])
    return vertices, arrows


def apply(columns, vector):
    image = 0
    while vector:
        bit = vector & -vector
        image ^= columns[bit.bit_length() - 1]
        vector ^= bit
    return image


def morphism_homology(source, target):
    """Build the complete mod-G differential, check it, then eliminate."""
    a, da = source
    b, db = target
    basis = {}
    grades = []
    for i, (c, u, q) in enumerate(a):
        for j, (d, v, r) in enumerate(b):
            for length in range(c ^ d, 3, 2):
                basis[i, j, length] = len(grades)
                grades.append((v - u, r - q - length))

    columns = []
    for (i, j, length), index in basis.items():
        u, q = grades[index]
        column = 0
        # Compose before and after the chosen path. Signs disappear over F_2.
        for x, y, k in da:
            if y == i and k + length < 3:
                column ^= 1 << basis[x, j, k + length]
        for x, y, k in db:
            if x == j and k + length < 3:
                column ^= 1 << basis[i, y, k + length]
        bits = column
        while bits:
            bit = bits & -bits
            require(grades[bit.bit_length() - 1] == (u + 1, q), "wrong degree")
            bits ^= bit
        columns.append(column)
    require(all(apply(columns, v) == 0 for v in columns), "d^2 is nonzero")

    # Each new pivot removes one dimension at the source and one at the target.
    ranks = Counter(grades)
    pivots = {}
    for grade, v in zip(grades, columns):
        while v:
            p = v.bit_length() - 1
            if p not in pivots:
                pivots[p] = v
                ranks[grade] -= 1
                ranks[grades[p]] -= 1
                break
            v ^= pivots[p]
    require(min(ranks.values()) >= 0, "negative dimension")
    return +ranks


def main():
    a, meridian = arc(0), arc(1)
    require(morphism_homology(meridian, a) == {(0, -1): 1}, "meridian control")
    require(morphism_homology(a, a) == {(0, 0): 1, (0, -2): 1}, "unlink control")
    vertices, arrows = special(1)
    try:
        # Change an endpoint degree. An ungraded rank check would miss this.
        morphism_homology(a, ([(0, 0, 0)] + vertices[1:], arrows))
    except ValueError as exc:
        require(str(exc) == "wrong degree", "unexpected rejection")
    else:
        raise ValueError("corrupted grading accepted")

    for n in range(1, 8):
        f = special(n)
        require(not morphism_homology(meridian, f), f"meridional contribution {n}")
        actual = morphism_homology(a, f)
        expected = Counter()
        for i in range(n):
            for offset in (2 * i, 2 * i + 3):
                for shift in (-1, 0):  # Bockstein copies from reduction modulo G
                    u = -n + offset + shift
                    expected[u, 2 * u - 1] += 1
        require(actual == expected, f"zero-arc grading {n}")
        # Cone normalization and q shift add two to this mod-G quantum degree.
        euler = Counter()
        for (u, q), count in actual.items():
            for h in (u, u + 1):
                euler[q + 2] += (-1 if h % 2 else 1) * count
        require(2 * actual.total() == 8 * n and not any(euler.values()), f"model {n}")
        for m in range(1, 8):
            reduced = morphism_homology(special(m), f)
            require(reduced.total() == 16 * min(m, n), f"pair {m}, {n}")
    print("Passed controls, 7 graded arc and formal cancellation checks, 49 special pairs.")


if __name__ == "__main__":
    main()
