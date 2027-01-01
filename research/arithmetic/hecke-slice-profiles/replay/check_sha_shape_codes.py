"""Finite alternating-form checks for HECKE_SHA_SHAPE_CODES.md, using exact rationals."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod


def form_ranks(n):
    """Enumerate all binary alternating forms in the labelled coordinate basis."""
    pairs = list(combinations(range(n), 2))
    for mask in range(1 << len(pairs)):
        rows = [0] * n
        for bit, (i, j) in enumerate(pairs):
            if (mask >> bit) & 1:
                rows[i] |= 1 << j
                rows[j] |= 1 << i
        pivots = {}
        for row in rows:
            while row:
                lead = row.bit_length() - 1
                if lead not in pivots:
                    pivots[lead] = row
                    break
                row ^= pivots[lead]
        yield len(pivots)


def mass(parts):
    """Formula (2), where parts are the exponents of paired factors."""
    def factors(count, step):
        return prod(1 - Fraction(1, 2**(step * i)) for i in range(1, count + 1))

    top = factors(2 * len(parts), 1)
    bottom = prod(factors(a, 2) for a in Counter(parts).values())
    power = sum(comb(2 * sum(r > j for r in parts), 2) for j in range(1, max(parts) + 1))
    return top / bottom / 2**power


def paths(n, height, ranks, step=1):
    """Aggregate paths by drops using only matrix enumeration for the probabilities."""
    if not n:
        yield (), Fraction(1)
    elif step <= height:
        for rank, count in ranks[n].items():
            transition = Fraction(count, ranks[n].total())
            for tail, p in paths(n - rank, height, ranks, step + 1):
                yield (step,) * (rank // 2) + tail, transition * p


def check_first_tests(forms, ranks):
    # The first seven rank-two forms and first three rank-four forms in mask order.
    selected = {r: [i for i, rank in enumerate(forms) if rank == r][:size]
                for r, size in [(2, 7), (4, 3)]}
    admitted = Counter()
    success = Counter()
    for i, label in product(range(64), range(4)):
        if label == 0 and i in selected[2]:
            bit = 0
        elif forms[i] == 0 or (label == 0 and i in selected[4]):
            bit = 1
        else:
            continue
        admitted[bit] += 1
        for rest, p in paths(4 - forms[i], 3, ranks, step=2):
            parts = (1,) * (forms[i] // 2) + rest
            if sum(parts) == 4:
                assert parts == ((1, 3), (2, 2))[bit]
                success[bit] += p / 256
    assert admitted == {0: 7, 1: 7}
    assert success == {0: Fraction(7, 1024), 1: Fraction(7, 1024)}
    print("256 first tests: 7 admitted per bit, joint mass 7/1024 per successful bit")


def check_interval_tests(forms):
    # A two-plane has three nonzero vectors. Read the alternating form on
    # a basis independently of the Pfaffian formula used for the cover.
    planes = {tuple(sorted((x, y, x ^ y))) for x, y in combinations(range(1, 16), 2)}
    assert len(planes) == 35

    def wedge(x, y):
        return sum(((((x >> i) & (y >> j)) ^ ((x >> j) & (y >> i))) & 1) << t
                   for t, (i, j) in enumerate(combinations(range(4), 2)))

    masks = {wedge(x, y) for x, y, _ in planes}
    assert len(masks) == 35
    for z, rank in enumerate(forms):
        assert sum((z & mask).bit_count() % 2 for mask in masks) == {0: 0, 2: 16, 4: 20}[rank]

    def pf(z):
        return ((z & (z >> 5)) ^ ((z >> 1) & (z >> 4)) ^ ((z >> 2) & (z >> 3))) & 1

    assert all(pf(z) == (r == 4) for z, r in enumerate(forms))
    pairs = [(a, b) for a, b in product(range(64), repeat=2) if pf(a) ^ pf(b) ^ pf(a ^ b)]
    assert len(pairs) == 63 * 32
    for a, b in pairs:
        for origin in range(64):
            assert sum(forms[origin ^ t] == 4 for t in (0, a, b, a ^ b)) in (1, 3)
    assert Fraction(len(pairs), 64**4) == Fraction(63, 2**19)
    print("B: 35 plane tests and 2016 polar pairs at each of 64 origins")

    # Formal coefficient vectors of H_i + j V_0 with H_0 = 0.
    cells = [(1 << i if i else 0) | j for i in range(7) for j in range(2)]
    sizes = Counter()
    for origin, *others in combinations(cells, 4):
        offsets = [origin ^ x for x in others]
        a, b, c = offsets
        size = len({0, a, b, c, a ^ b, a ^ c, b ^ c, a ^ b ^ c})
        sizes[size] += 1
        assert (size == 4) == (a ^ b == c)
    assert sizes == {4: 21, 8: 980}
    print("B: 21 rectangles and 980 independent four-cell tests on seven rows")

    # Pair each of the two equal-bit rows in a balanced split. Exhaust
    # both origins and all assignments on the zero rectangle of odd parity.
    hits = 0
    for h1, h2, h3, v, parity0, parity1 in product(range(2), repeat=6):
        h = (0, h1, h2, h3)
        if sum(h) != 2 or v or not (parity0 and parity1):
            continue
        hits += 1
        for origin in (0, 1):
            active = [(i, j) for i in range(4) for j in range(2) if not (origin ^ h[i] ^ (j & v))]
            assert len(active) == 4 and len({i for i, j in active}) == 2
            for third in product(range(2), repeat=4):
                if sum(third) % 2 == (parity0, parity1)[origin]:
                    assert any(third) and not all(third)
    assert Fraction(hits * 35, 64**2) == Fraction(105, 4096)
    print("A: 3 of 64 comparison patterns, both origins and all odd third-bit assignments")


def verify():
    forms = list(form_ranks(4))
    ranks = {2: Counter(form_ranks(2)), 4: Counter(forms), 6: Counter(form_ranks(6))}
    assert ranks[4] == {0: 1, 2: 35, 4: 28}
    checked = 0
    for n, counts in ranks.items():
        assert counts.total() == 2**comb(n, 2) and all(r % 2 == 0 for r in counts)
        observed = dict(paths(n, 7, ranks))
        expected = {r: mass(r) for r in combinations_with_replacement(range(1, 8), n // 2)}
        assert observed == expected
        checked += len(expected)
        print(f"dimension {n}: {dict(sorted(counts.items()))}")
    print(f"{checked} terminating dimension paths through step 7 agree with (2)")

    assert mass((1, 3)) == Fraction(35, 256) == 20 * mass((2, 2))
    assert mass((1, 4, 4)) == mass((2, 2, 5))
    for k in range(1, 17):
        letters = {(i, 3*k + 1 - 2*i, 3*k - 1 + i) for i in range(1, k + 1)}
        assert len(letters) == k and {sum(r) for r in letters} == {6*k}
        assert all(1 <= x < y < z <= 4*k - 1 for x, y, z in letters)
        assert len({mass(r) for r in letters}) == 1
    print("20:1 raw ratio, equal-mass binary example and alphabets of sizes 1 through 16")
    check_first_tests(forms, ranks)
    check_interval_tests(forms)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify()
