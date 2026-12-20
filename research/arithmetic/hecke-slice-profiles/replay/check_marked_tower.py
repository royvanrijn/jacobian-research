"""Exact finite checks for the marked-product tower. Python 3, no dependencies.

Use Frobenius in the level-67 quintic and the proved twist formula.
No modular symbols or upper-level Hecke matrices are computed here.
"""

from functools import cache
from math import isqrt


def prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n) + 1))


def bit(ell, q):
    v = pow(ell, (q - 1) // 2, q)
    assert v in (1, q - 1)
    return int(v != 1)


def label(ell, qs):
    return sum(bit(ell, q) << i for i, q in enumerate(qs))


def multiply(a, b, p):
    # F_p[X]/(X^5+2X^3-4X^2+6X-4).
    c = [0] * 9
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    for i in range(8, 4, -1):
        for j, t in enumerate((4, -6, 4, -2)):
            c[i - 5 + j] += t * c[i]
    return tuple(x % p for x in c[:5])


@cache
def cycle(p):
    """Test order 3 and distinguish the two classes of order 5."""
    assert prime(p) and p not in (2, 67)
    one = (1, 0, 0, 0, 0)
    x = (0, 1, 0, 0, 0)
    orbit = [x]
    for i in range(1, 6):
        f = one
        for b in bin(p)[2:]:
            f = multiply(f, f, p)
            if b == "1":
                f = multiply(f, orbit[-1], p)
        if f == x:
            break
        orbit.append(f)
    assert f == x and i in (1, 2, 3, 5)  # discriminant (16*67)^2, group A5
    if i != 5:
        return i
    # In a 5-cycle, list all roots in Frobenius order. The Vandermonde
    # changes sign under odd relabelling. Rotating the start is even.
    v = one
    for j, y in enumerate(orbit):
        for z in orbit[:j]:
            v = multiply(v, tuple(t - u for t, u in zip(y, z)), p)
    assert v[1:] == (0,) * 4 and (v[0] ** 2 - (16 * 67) ** 2) % p == 0
    return 5 if v[0] == 16 * 67 % p else -5


# The common probes a, b, then h_i, l_i. Row j of LEVELS assigns
# one prime per prefix, ordered by the integer encoded below.
PROBES = [53, 89, 29, 257, 977, 1433, 458357, 188401]
LEVELS = [
    [3391, 6359],
    [77479, 145799, 141959, 42943, 119447, 23663, 173599, 129631],
    [
        4998439,
        1434991,
        4460039,
        4143023,
        1181407,
        305927,
        269183,
        2028319,
        497047,
        748207,
        1706591,
        2476703,
        1442783,
        752351,
        902471,
        2957023,
        2749687,
        2958647,
        1094831,
        4986439,
        800231,
        5341871,
        1502143,
        798647,
        2857711,
        2078887,
        6058519,
        5688143,
        801247,
        951887,
        1563623,
        1647119,
        814063,
        1125143,
        2656351,
        861871,
        1120159,
        2334911,
        299743,
        284423,
        948671,
        2464271,
        1999343,
        272807,
        1807511,
        528911,
        4338703,
        3927271,
        990559,
        2570431,
        1982207,
        1615351,
        1912991,
        3054119,
        1668847,
        535919,
        3632663,
        1537847,
        5750191,
        5497463,
        1749431,
        3234839,
        1928071,
        1519391,
    ],
]


def shifted(a):
    # Coefficient bit S represents the monomial indexed by subset S.
    result = 0
    s = a
    while s:
        result |= 1 << s
        s = (s - 1) & a
    return result


def times(x, y):
    # Direct multiplication of squarefree monomials with x_i^2=0.
    z = 0
    while x:
        i = (x & -x).bit_length() - 1
        x &= x - 1
        t = y
        while t:
            j = (t & -t).bit_length() - 1
            t &= t - 1
            if i & j == 0:
                z ^= 1 << (i | j)
    return z


def rank(rows):
    basis = {}
    for v in rows:
        while v:
            n = v.bit_length()
            if n not in basis:
                basis[n] = v
                break
            v ^= basis[n]
    return len(basis)


def parity_test(a, b, d):
    # Read the d-1 low bits of each vector. If they span one line,
    # one final query tests its unique relation on the two high bits.
    top = 1 << (d - 1)
    left, right = a & (top - 1), b & (top - 1)
    if left == right == 0:
        return False
    if left == 0:
        return bool(a & top)
    if right == 0:
        return bool(b & top)
    if left == right:
        return bool((a ^ b) & top)
    return True


def check_table(d):
    n = 2**d
    quadratic = sum(1 << s for s in range(n) if s.bit_count() == 2)
    full = set()
    planes = {}
    rows = []
    for a in range(n):
        row = 0
        for b in range(n):
            z = times(shifted(a), shifted(b))
            assert z == shifted(a) ^ shifted(b) ^ shifted(a ^ b)
            assert bool(z) == bool(z & quadratic) == (0 not in (a, b, a ^ b))
            assert parity_test(a, b, d) == bool(z)
            if z:
                row |= 1 << b
                full.add(z)
                plane = frozenset((a, b, a ^ b))
                assert planes.setdefault(z & quadratic, plane) == plane
        rows.append(row)
    assert len(planes) == len(full) == (n - 1) * (n - 2) // 6
    assert sum(row.bit_count() for row in rows) % 4 == 2
    for bit_index in range(d):
        flipped = (n - 1) ^ (1 << bit_index)
        assert rows[n - 1] >> flipped & 1 and rows[flipped] >> (n - 1) & 1
    assert len(set(rows)) == n and rank(rows) == n - 2
    assert rank(full) == n - 1 - d and rank(planes) == d * (d - 1) // 2
    print(
        f"d={d}: {len(planes)} planes, ranks {rank(full)}, {rank(planes)}, {rank(rows)}"
    )


def check_tree():
    assert all(cycle(p) == 3 for p in PROBES)
    assert abs(cycle(7)) == 5
    paths = [(67, 7)]
    assert [label(p, paths[0]) for p in PROBES[:2]] == [1, 2]
    choices = set(paths[0])
    for j, levels in enumerate(LEVELS, 1):
        next_paths = []
        decoded = set()
        assert len(levels) == len(paths) * 2**j
        for idx, q in enumerate(levels):
            path = paths[idx >> j]
            assert q not in choices and q % 8 == 7 and cycle(q) == cycle(7)
            choices.add(q)
            assert all(bit(p, q) == 0 for p in path)
            qs = path + (q,)
            next_paths.append(qs)
            d = j + 2
            mask = sum(1 << s for s in range(2**d) if s.bit_count() == 2)
            a, b, *probes = [shifted(label(p, qs)) for p in PROBES[: 2 * d - 2]]
            controls = [times(a, t) & mask for t in [b] + probes[::2]]
            assert rank(controls) == j + 1
            words = {}
            for v in range(2**j):
                w = controls[0]
                for i, c in enumerate(controls[1:]):
                    if v >> i & 1:
                        w ^= c
                words[w] = v
            # Decode using the product equations, without looking up the bits.
            columns = tuple(words[times(a, t) & mask] for t in probes[1::2])
            decoded.add(columns)
            prefix = idx
            for i in range(j, 0, -1):
                assert tuple(c >> (i - 1) & 1 for c in columns) == tuple(
                    (prefix >> s & 1) if s < i else 0 for s in range(j)
                )
                prefix >>= i
        assert len(decoded) == 2 ** (j * (j + 1) // 2)
        paths = next_paths
        print(f"depth {j}: {len(decoded)} different arrays on {2 * d - 2} probes")
    # At one leaf exhibit all Frobenius labels by actual order-three primes.
    seen = {}
    for p in range(3, 100000, 2):
        if p == 67 or not prime(p) or cycle(p) != 3:
            continue
        seen.setdefault(label(p, paths[0]), p)
        if len(seen) == 2 ** len(paths[0]):
            break
    assert len(seen) == 2 ** len(paths[0])
    print(
        "first leaf", paths[0], "all", len(seen), "labels through", max(seen.values())
    )


if __name__ == "__main__":
    check_tree()
    for dimension in range(2, 7):
        check_table(dimension)
