"""Exact interior character check for ABELIAN_THREEFOLD_SIEGEL_UNIFORMITY.md."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import ceil, gcd


def require(condition, data):
    if not condition:
        raise ValueError(data)


def signed(m, triple):
    return sorted(a for x in triple for a in (x, -x % m))


def rational(m, triple):
    roots = signed(m, triple)
    return all(sorted(u * x % m for x in roots) == roots
               for u in range(1, m) if gcd(u, m) == 1)


def hodge_triples(m):
    for triple in combinations_with_replacement(range(m), 3):
        if gcd(m, *triple) == 1 and rational(m, triple):
            yield triple


def by_blocks(m):
    """Second construction from whole primitive root orbits and pair signs."""
    blocks = []
    for d in range(1, m + 1):
        if m % d:
            continue
        if d <= 2:
            blocks.append([m // d % m])
        else:
            blocks.append([x * (m // d) for x in range(1, (d + 1) // 2)
                           if gcd(x, d) == 1])
    triples = set()
    for n in range(1, 4):
        for parts in combinations_with_replacement(blocks, n):
            reps = sum(parts, [])
            if len(reps) == 3 and gcd(m, *reps) == 1:
                for values in product(*[(x, -x % m) for x in reps]):
                    triples.add(tuple(sorted(values)))
    return triples


def weights(m, triple):
    pairs = [(a + b) % m for a, b in combinations_with_replacement(triple, 2)]
    g = gcd(m, *pairs)
    require(g in (1, 2), (m, triple, g))
    return m // g, tuple(sorted(j // g for j in pairs if j))


def minimum(e, js):
    # On a left-open, right-closed step the right endpoint minimizes the slack.
    points = {Fraction(i, j) for j in js for i in range(1, j + 1)}
    return min((sum(ceil(t * j) for j in js) - 1 - (e - 1) * t, t)
               for t in points)


def tensor_at_six(triple):
    # If all six entries have order dividing 6 then so do x and y.
    return any(signed(6, (x, (x + y) % 6, (x - y) % 6)) == signed(6, triple)
               for x, y in product(range(6), repeat=2))


def main():
    require(not rational(5, (0, 0, 1)), "incomplete cyclotomic block")
    require(tensor_at_six((0, 0, 3)), "order-two control")
    require(minimum(2, (1, 1))[0] == 0, "sharp equality")
    # Positive slope and the endpoint 1 alone do not suffice in general.
    require(minimum(5, (2, 3))[0] < 0, "missed intermediate failure")
    counts = Counter()
    failures = set()
    for m in range(1, 31):
        triples = set(hodge_triples(m))
        require(triples == by_blocks(m), ("orbit mismatch", m))
        for triple in sorted(triples):
            e, js = weights(m, triple)
            counts[e] += 1
            if e == 1:
                require(not js and m <= 2, (m, triple))
                continue
            slack, t = minimum(e, js)
            if slack < 0:
                failures.add((m, triple, e, js, slack, t))
                require(not tensor_at_six(triple), ("tensor compatible", m, triple))
            else:
                require(sum(js) >= e, (m, triple, js))
    expected = {(6, a, 6, (1, 1, 2), -2, 1) for a in [(0, 0, 1), (3, 3, 4)]}
    require(failures == expected, failures)
    require(counts == {1: 2, 2: 6, 3: 18, 4: 12, 5: 8, 6: 42, 7: 16,
                       8: 16, 9: 16, 10: 8, 12: 72, 15: 16, 20: 16,
                       24: 16, 30: 16}, counts)
    print("Triples by projective order", dict(sorted(counts.items())))
    print("Total", counts.total(), "including", counts[1], "projectively trivial")
    print("Failures", sorted(failures))
    print("Both failures excluded by the signed tensor test")


if __name__ == "__main__":
    main()
