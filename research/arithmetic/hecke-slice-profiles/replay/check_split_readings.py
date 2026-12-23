"""Audit fixed readings and the three-query adversary. Python 3.10+, no -O."""

from collections import Counter
from itertools import combinations, permutations, product

PAIRS = [p for p in range(64) if p.bit_count() == 2]
SPLITS = [s for s in range(32) if s.bit_count() == 3]
STARS = [(p, q, 63 ^ p ^ q) for p in PAIRS for q in PAIRS if not p & q]


def kernels():
    level = {frozenset({0})}
    while level:
        yield from level
        level = {w.union(x ^ v for v in w) for w in level
                 for x in range(64) if x.bit_count() % 2 == 0 and x not in w}


def candidates(a, b):
    cells = [[] for _ in range(4)]
    for i in range(6):
        cells[((a >> i) & 1) + 2 * ((b >> i) & 1)].append(1 << i)
    for cell in cells:
        if len(cell) >= 3:
            return [(x | y,) for x, y in combinations(cell[:3], 2)]
    doubles = [cell for cell in cells if len(cell) == 2]
    pairs = [x | y for x, y in doubles]
    actions = [(p,) for p in pairs]
    if len(doubles) == 3:
        actions.append(tuple(pairs))
    else:
        assert len(doubles) == 2
        singles = sum(cell[0] for cell in cells if len(cell) == 1)
        x, y = doubles[0]
        for u, v in (doubles[1], doubles[1][::-1]):
            actions.append((singles, x | u, y | v))
    return actions


def swap(action, mask):
    for p in action:
        if (mask & p).bit_count() == 1:
            mask ^= p
    return mask


def audit_adaptive():
    # Complementing any query leaves its answer unchanged.
    checked = 0
    for a, b in product(range(32), repeat=2):
        held = {a} & set(SPLITS)
        for s in set(SPLITS) - held:
            assert any(a & p in (0, p) and (p & s).bit_count() == 1 for p in PAIRS)
        actions = candidates(a, b)
        assert len(set(actions)) == len(actions) <= 4
        assigned = {}
        for action in actions:
            assert all(p in PAIRS for p in action)
            assert len(action) == 1 or (len(action) == 3 and sum(action) == 63
                                       and action in STARS)
            moved = [s for s in SPLITS if swap(action, s) not in (s, 63 ^ s)]
            assert len(moved) == 6
            s = next(s for s in moved if s not in held)
            assigned[action] = s
            held.add(s)
        for c in range(32):
            # Test the observed parities directly on every possible edge pair.
            action = next(t for t in actions
                          if all(((p ^ swap(t, p)) & row).bit_count() % 2 == 0
                                 for p in PAIRS for row in (a, b, c)))
            s = assigned[action]
            remaining = set(SPLITS) - {s}
            if len(action) == 3:
                v = swap(action, s)
                assert min(v, 63 ^ v) in remaining
            checked += 1
    assert checked == 32**3
    print("Adaptive list and last change checked on", checked, "query triples")


def main():
    audit_adaptive()
    assert len(STARS) == 90
    images = [[sum(1 << perm[i] for i in range(6) if x >> i & 1)
               for x in range(64)] for perm in permutations(range(6))]
    counts = Counter()
    for w in kernels():
        # Restrict the coefficient matrix to the even six-bit space.
        # The observed pair labels can be represented by cosets of w.
        names = {p: min(p ^ k for k in w) for p in PAIRS}
        fixed = [v for v in images if all((p ^ v[p]) in w for p in PAIRS)]
        recoverable = 0
        for s in SPLITS:
            invariant = all(v[s] in (s, 63 ^ s) for v in fixed)
            positive, negative = set(), set()
            for star in STARS:
                all_cross = all((p & s).bit_count() == 1 for p in star)
                record = tuple(names[p] for p in star)
                (positive if all_cross else negative).add(record)
            assert invariant == positive.isdisjoint(negative)
            recoverable += invariant
        rank = 5 - (len(w).bit_length() - 1)
        counts[rank, recoverable] += 1
    assert counts == {
        (0, 0): 1, (1, 0): 21, (1, 1): 10,
        (2, 0): 30, (2, 1): 80, (2, 2): 45,
        (3, 1): 20, (3, 2): 45, (3, 4): 90,
        (4, 4): 15, (4, 10): 16, (5, 10): 1,
    }
    print("All", sum(counts.values()), "kernels, ten splits and 90 ordered stars")
    for d in range(6):
        print("Rank", d, {n: counts[d, n] for n in range(11) if counts[d, n]})


if __name__ == "__main__":
    main()
