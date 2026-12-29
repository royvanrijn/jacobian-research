"""Finite lattice checks in W18, in the coordinates of W9 (no group table)."""

from check_weil_sylow import act, determinant
from check_weil_transfer import dot, mul, one, roots, w, zero


def trace(pair):
    return 2*pair[0] - pair[1]


def root_orbit():
    # Coordinates are three times the normalized root. Use the actual
    # reflection matrices, independently of the Gram-coordinate traversal.
    initial = tuple(mul((2, 1), a) for a in roots[0])
    orbit, seen = [initial], {initial}
    fixed = [0]*10
    for v in orbit:
        assert dot(v, v) == (18, 0)
        for i in range(10):
            u = tuple(act([i+1], v))
            fixed[i] += int(u == v)
            if u not in seen:
                seen.add(u)
                orbit.append(u)
                assert len(seen) <= 756
    assert len(orbit) == 756 and fixed == [270]*10
    # Two equal branch permutations per generator.
    genus = 1 - len(orbit) + sum((len(orbit)-n)//2 for n in fixed)
    assert genus == 1675
    print(f"{len(orbit)} roots, 270 fixed per reflection, genus {genus}")
    return orbit


def frame(orbit):
    basis = [[a if i == j else zero for i in range(6)]
             for j in range(6) for a in (one, w)]
    matrix = [[trace(dot(v, b)) for b in basis] for v in orbit]
    # Exhibit twelve rows giving an invertible trace pairing at seven.
    # The unnormalized six-vector minor is the one from W12.
    minor = [roots[i-1] for i in (1, 2, 3, 7, 9, 10)]
    assert determinant(minor) == (1, -1)
    for v in minor:
        norm = dot(v, v)
        assert norm in ((2, 0), (6, 0))
        scale = (3, 0) if norm == (2, 0) else (2, 1)
        u = tuple(mul(scale, x) for x in v)
        assert u in orbit and tuple(mul(w, x) for x in u) in orbit
    cols = list(zip(*matrix, strict=True))
    for i, x in enumerate(cols):
        for j, y in enumerate(cols):
            product = sum(a*b for a, b in zip(x, y, strict=True))
            assert product == 9*252*trace(dot(basis[i], basis[j]))
    print("Trace matrix has rank 12 mod 7 and multiplier 252")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all assertions are checked.")
    frame(root_orbit())
