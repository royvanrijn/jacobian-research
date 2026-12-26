"""Exact scalar bounds for BP3 in THREE_CELL_SIX_BOUNDARY_PATHS.md."""

from fractions import Fraction as Q
from math import factorial


def taylor(x, degree):
    return sum(x**j / factorial(j) for j in range(degree + 1))


def lower_f(t):
    return (t * taylor(Q(".245") * t*t, 16)
            * (1 - taylor(-Q(".23") * t*t, 16)))


def lower_g(t):
    return Q("1.25") * (
        2 * taylor(-Q(".165") * t*t - Q(".432") * t, 17)
        + 2 * taylor(-Q(".125") * t*t - Q(".8") * t, 17)
        + taylor(-Q(".125") * t*t - Q(".4") * t, 17))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for this check")
    r = Q(".9335")
    assert r / 4 >= Q(".23")
    assert r - Q(1, 2) - (1-r)/4 - Q(1, 24) - Q(1, 8) >= Q(".245")
    assert (1-r)/2 + Q(1, 8) <= Q(".165")
    assert (1-r/2) * Q(".8") <= Q(".432")
    # 3.14 < pi < 22/7
    assert Q("1.25")**2 < Q("3.14")/2
    assert 2 * Q(22, 7) < Q("2.51")**2
    knots = list(map(Q, ["0", "1", "1.3", "1.5", "1.7", "2"]))
    bounds = [(0, 310), (26, 239), (63, 198), (105, 163), (167, 119), (320, 0)]
    for i, (left, right) in enumerate(bounds):
        assert lower_f(knots[i]) >= Q(left, 100)
        if i+1 < len(knots):
            assert lower_g(knots[i+1]) >= Q(right, 100)
        else:
            assert right == 0
        assert left + right > 251
    print("BP3 scalar lower bounds passed on all six intervals")


if __name__ == "__main__":
    main()
