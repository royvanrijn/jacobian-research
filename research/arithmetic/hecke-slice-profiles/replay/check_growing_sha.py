"""Exact finite checks of (6)–(8) in HECKE_GROWING_SHA.md. No twist counts."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb, prod


def alternating_counts(n):
    """Enumerate all binary alternating forms, eliminating with binary row XOR."""
    pairs = list(combinations(range(n), 2))
    counts = Counter()
    for mask in range(1 << len(pairs)):
        rows = [0] * n
        for bit, (i, j) in enumerate(pairs):
            if mask >> bit & 1:
                rows[i] |= 1 << j
                rows[j] |= 1 << i
        pivots = {}
        for row in rows:
            while row:
                lead = row.bit_length()
                if lead not in pivots:
                    pivots[lead] = row
                    break
                row ^= pivots[lead]
        counts[n - len(pivots)] += 1
    return counts


def transitions(limit):
    """Border an alternating form by one random row and its transpose."""
    table = [{0: Q(1)}]
    for _ in range(limit):
        new = Counter()
        for r, mass in table[-1].items():
            # The new functional kills the radical with probability 2^(-r).
            new[r + 1] += mass / 2**r
            if r:
                new[r - 1] += mass * (1 - Q(1, 2**r))
        table.append(new)
    return table


def partitions(size, cap):
    if not size:
        yield ()
    for j in range(min(size, cap), 0, -1):
        for rest in partitions(size - j, j):
            yield (j,) + rest


def d(n, base):
    return prod(1 - Q(1, base**i) for i in range(1, n + 1))


def weight(parts, b):
    """Equation (6) divided by c_b."""
    columns = [sum(k >= i for k in parts) for i in range(1, max(parts, default=0) + 1)]
    return prod(Q(1, 2**(k * (2*k + 2*b - 1))) / d(k - following, 4)
                for k, following in zip(columns, columns[1:] + [0]))


def check():
    if not __debug__:
        raise RuntimeError("Run without -O so the checks are enabled.")
    table = transitions(25)
    matrices = 0
    for n in range(7):
        counts = alternating_counts(n)
        assert sum(counts.values()) == 2**comb(n, 2)
        assert {k: Q(v, sum(counts.values())) for k, v in counts.items()} == table[n]
        matrices += sum(counts.values())

    cases = ties = 0
    for b in (0, 1):
        for h in range(13):
            total = Q(0)
            for parts in partitions(h, h):
                cases += 1
                n = b + 2 * len(parts)
                mass = Q(1, 2**comb(n, 2)) * d(b, 2) / d(n, 2)
                for j in range(1, max(parts, default=0) + 1):
                    r = n - 2 * parts.count(j)
                    mass *= table[n][r]
                    n = r
                assert n == b and mass == weight(parts, b)
                total += mass
                if parts:
                    j, rest = parts[0], parts[1:]
                    multiplicity = parts.count(j)
                    ties += multiplicity > 1
                    removed = weight(rest, b + 2) * Q(1, 2**((2*b + 1)*j))
                    assert mass == removed / (1 - Q(1, 4**multiplicity))
                    if multiplicity > 1:
                        assert mass != removed * Q(4, 3)
            assert total == Q(1, 2**((2*b + 1)*h)) / d(h, 4)
    print(f"PASS {matrices} alternating matrices, {cases} parity/partition cases, {ties} ties")


if __name__ == "__main__":
    check()
