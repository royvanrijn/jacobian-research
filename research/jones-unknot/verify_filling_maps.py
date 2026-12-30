"""Verify the finite quiver block in FILLING_MAP_COMPATIBILITY.md."""

from itertools import product

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


# Entries are (source, target, path). Only pure powers survive.
# The empty word is an identity. Addition uses symmetric difference.
def compose(first, second):
    result = set()
    for x, y, p in first:
        for w, z, q in second:
            if y == w and len(set(p+q)) <= 1:
                result ^= {(x, z, p+q)}
    return result


def bracket(first, second):
    return compose(first, second) ^ compose(second, first)


def cap(x):
    return 0 < x[-1] < 5


def degrees(x):
    a, b, row, col = x
    return (3*(a+b)+row+col, 4*(a+b)+2*row+(0, 1, 3, 5, 7, 8)[col])


def homogeneous(arrows, du, dq):
    for x, y, path in arrows:
        assert (cap(x) ^ cap(y)) == path.count("s") % 2
        u, q = degrees(x)
        l, m = degrees(y)
        assert (l-u, m-q-path.count("s")-2*path.count("D")) == (du, dq)


def check_block():
    basis = set(product(range(2), range(2), range(2), range(6)))
    unit = {(x, x, "") for x in basis}
    curvature = {(x, x, "D") for x in basis if cap(x)}
    central = {(x, x, path) for x in basis for path in ("D", "ss")}
    d, reverse, gh, back, jump = (set() for _ in range(5))
    for x in basis:
        a, b, row, col = x
        if col < 5:
            path = ("s", "D", "ss", "D", "s")[col]
            y = (a, b, row, col+1)
            d.add((x, y, path))
            gh.add((y, x, "s" if path == "s" else ""))
            if path == "D":
                reverse.add((y, x, ""))
        if row == 0:
            y = (a, b, 1, col)
            gh.add((y, x, ""))
            if not cap(x):
                d.add((x, y, "D"))
        if a:
            back.add((x, (0, b, row, col), ""))
        if not b:
            jump.add((x, (a, 1, row, col), ""))
    homogeneous(d, 1, 0)
    homogeneous(gh, -1, -2)
    homogeneous(reverse, -1, -2)
    homogeneous(back, -3, -4)
    homogeneous(jump, 3, 4)
    assert not compose(d, d)
    assert bracket(d, gh) == central
    assert bracket(d, reverse) == curvature
    deformed = d ^ reverse ^ back
    assert compose(deformed, deformed) == curvature
    assert bracket(deformed, {(y, x, "") for x, y, _ in back}) == unit
    for operator in (d, reverse, back):
        assert not bracket(operator, jump)
    assert not compose(d ^ jump, d ^ jump)
    opposite = {(y, x, "") for x, y, _ in jump}
    assert bracket(d ^ jump, opposite) == unit
    # Reusing the same direction for the backwards arrows would add 1.
    assert bracket(opposite, jump) == unit
    print("48 generators: gradings, G homotopy, curvature, commutation and contractions passed")


def check_euler():
    # a, b, cone copy, then four stable offsets in the length-four special
    offsets = [(3*(a+b)+c+i, 2*(a+b)+c+i)
               for a, b, c in product(range(2), repeat=3) for i in (0, 2, 3, 5)]
    assert len(offsets) == 32
    poly = [0]*11
    for u, j in offsets:
        poly[j] += (-1)**u
    factors = [(3, -1), (2, 1), (1, -1), (2, -1), (2, -1)]
    expected = [1]
    for k, sign in factors:
        expected = [x+sign*y for x, y in zip(expected+[0]*k, [0]*k+expected, strict=True)]
    assert poly == expected
    print("32 stable degrees: integral Euler product passed")


if __name__ == "__main__":
    check_block()
    check_euler()
