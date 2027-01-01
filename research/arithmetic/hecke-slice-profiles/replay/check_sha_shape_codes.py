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


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify()
