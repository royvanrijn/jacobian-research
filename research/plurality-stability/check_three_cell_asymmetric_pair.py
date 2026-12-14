"""Exact stationary-point check for the two angular cap comparisons."""

from collections import Counter
from functools import reduce
from itertools import combinations_with_replacement, product

from flint import fmpz_poly as Poly

X = Poly([0, 1])
ONE = Poly([1])


def determinant(matrix):
    if not matrix:
        return ONE
    return sum(
        (
            (-1) ** i * a * determinant([r[:i] + r[i + 1 :] for r in matrix[1:]])
            for i, a in enumerate(matrix[0])
            if a
        ),
        Poly([]),
    )


def add(a, b):
    return [s + t for s, t in zip(a, b, strict=True)]


def sub(a, b):
    return [s - t for s, t in zip(a, b, strict=True)]


def scale(c, a):
    return [c * s for s in a]


def states(paired):
    # L/H are the low and high sum regions, P/Q the large differences.
    # In a pair the smaller cap comes first.
    for p, q in product(range(2), repeat=2):
        if not (p or q):
            names = ["LL"]
        elif not q:
            names = ["LL", "PL", "PP"]
        elif not p:
            names = ["LL", "QL", "QQ"]
        else:
            names = ["LL", "HH", "ML", "MM", "MH", "PL", "PM", "PH", "PP", "QL", "QM", "QH", "QQ"]
        for name in sorted({s if paired else s[0] for s in names}):
            yield p, q, name


def polynomial(case, paired):
    masks = [[i for i in range(3) if case[i][side]] for side in range(2)]
    if not all(masks):
        return None
    n = sum(map(len, masks)) - 2
    eye = [[ONE * int(i == j) for j in range(n + 1)] for i in range(n + 1)]
    e = eye[-1]
    variables = iter(eye[:-1])
    columns = []
    for mask in masks:
        row, last = [scale(0, e)] * 3, e
        for i in mask[:-1]:
            row[i] = next(variables)
            last = sub(last, row[i])
        row[mask[-1]] = last
        columns.append(row)

    matrix = [[Poly([]) for _ in eye] for _ in eye]
    tests = columns[0] + columns[1]

    def term(c, left, right):
        # Symmetrize by adding the transpose, doubling the whole slack.
        for i, s in enumerate(left):
            for j, t in enumerate(right):
                if s and t:
                    matrix[i][j] += c * s * t
                    matrix[j][i] += c * s * t

    for j, k in enumerate([5 - 4 * X, 4 * X] if paired else [4 * X]):
        # k = 4 times cap width. H, S, D, xi have scale 192.
        u, v = scale(k, e), scale(8 - k, e)
        h = 48 * k - 6 * k * k
        s = 48 * k - 9 * k * k if j == 0 else Poly([64])
        d = 48 * k - 6 * (h - s)
        xi = 4 * h - 3 * s - 48 * k
        # Six times the scaled slack, before symmetrization.
        term(6 * s - 96 * k + 2 * d, e, e)
        for p, q, (_, _, name) in zip(*columns, case, strict=True):
            tag = name[j]
            m, diff = scale(4, add(p, q)), scale(4, sub(p, q))
            term(288 * k, p, q)
            term(-6 * d, p, p)
            term(-3 * xi, sub(p, q), sub(p, q))
            term(-18, m, m)
            term(18, diff, diff)
            if tag != "L":
                term(18, sub(m, u), sub(m, u))
            if tag == "H":
                term(-18, sub(m, v), sub(m, v))
            if tag == "P":
                term(-18, sub(diff, u), sub(diff, u))
            if tag == "Q":
                term(-18, add(diff, u), add(diff, u))
            tests.extend(
                {
                    "L": [sub(u, m)],
                    "H": [sub(m, v)],
                    "P": [sub(diff, u)],
                    "Q": [scale(-1, add(diff, u))],
                    "M": [sub(m, u), sub(v, m), sub(u, diff), add(u, diff)],
                }[tag]
            )
    return matrix, tests


def exclude_positive(polys, l, h, den=3, depth=0):
    """Exclude simultaneous positivity except possibly at subdivision points."""
    assert depth < 30
    unresolved = []
    for p in polys:
        # x = (l+h*t)/(den*(1+t)), t positive.
        a = sum(
            c * Poly([l, h]) ** i * Poly([den, den]) ** (p.degree() - i)
            for i, c in enumerate(p.coeffs())
        )
        if all(c <= 0 for c in a.coeffs()):
            return
        if any(c < 0 for c in a.coeffs()):
            unresolved.append(p)
    assert unresolved
    exclude_positive(unresolved, 2 * l, l + h, 2 * den, depth + 1)
    exclude_positive(unresolved, l + h, 2 * h, 2 * den, depth + 1)


def check(case, paired):
    data = polynomial(case, paired)
    if data is None:
        return "empty"
    matrix, tests = data
    block = [row[:-1] for row in matrix[:-1]]
    det = determinant(block)
    assert det
    value = determinant(matrix)
    if not value:
        return "zero"
    point = [
        determinant([row[:i] + [-row[-1]] + row[i + 1 : -1] for row in matrix[:-1]])
        for i in range(len(block))
    ] + [det]
    nums = [sum(a * b for a, b in zip(t, point, strict=True)) for t in tests]
    polys = [det, -value] + [p for p in nums if p]
    common = reduce(lambda a, b: a.gcd(b), polys)
    reduced = [p // common for p in polys]
    assert all(p * common == q for p, q in zip(reduced, polys, strict=True))
    for sign in (-1, 1):
        exclude_positive([sign * p for p in reduced], *((2, 3) if paired else (0, 2)))
    return "excluded"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for paired in (False, True):
        tally = Counter(
            check(case, paired) for case in combinations_with_replacement(states(paired), 3)
        )
        print("paired" if paired else "single", tally)
