"""Normalize 11 nonzero binary slopes on seven bits without triples or quads."""
from itertools import combinations
from collections import Counter
from functools import reduce
from operator import xor


BASIS = [1 << i for i in range(7)]
EXTRA = (15, 51, 85, 106)


def normalize():
    options = [x for x in range(1, 128) if x.bit_count() >= 4]
    shapes = set()
    for tail in combinations(options, 4):
        if any((x ^ y).bit_count() < 3 for x, y in combinations(tail, 2)):
            continue
        points = [0] + BASIS + list(tail)
        if len({x ^ y for x, y in combinations(points, 2)}) == 66:
            shapes.add(tail)
    return shapes


def orbit():
    shapes = {EXTRA}
    todo = [EXTRA]
    while todo:
        current = todo.pop()
        for i in range(7):
            high = 1 << i
            for x in current:
                if x & high:
                    # Invertible involution swapping basis vector i with x.
                    delta = x ^ high
                    candidate = tuple(sorted(
                        y ^ delta if y != x and y & high else y
                        for y in current))
                    if candidate not in shapes:
                        shapes.add(candidate)
                        todo.append(candidate)
            if i < 6:
                # Swap adjacent basis coordinates.
                candidate = tuple(sorted(
                    x ^ (3 << i) if (x >> i) & 3 in (1, 2) else x
                    for x in current))
                if candidate not in shapes:
                    shapes.add(candidate)
                    todo.append(candidate)
    return shapes


def bit(v, u):
    return (v & u).bit_count() & 1


SLOPES = BASIS + list(EXTRA)
KERNELS = [tuple(u for u in range(1, 128) if not any(bit(x, u) for x in group))
           for group in combinations(SLOPES, 5) if not reduce(xor, group)]
DIRECTIONS = sorted(set().union(*KERNELS))


def passes(planes):
    """Necessary conditions on twelve rank-two pairs with marked affine slopes."""
    if len(planes) != 12 or not all(0 < a < 128 and 0 < b < 128 and a != b
                                    for a, b in planes):
        raise ValueError("Expected twelve independent pairs of seven-bit masks")
    span = {0}
    for a, b in planes:
        for v in (a, b):
            span.update([x ^ v for x in span])
    if len(span) < 128:
        return False

    def labels(u):
        return [a*bit(b, u) ^ b*bit(a, u) for a, b in planes]

    if any(reduce(xor, labels(e)) for e in BASIS):
        return False
    odd = {u: {v for v, m in Counter(labels(u)).items() if v and m % 2}
           for u in DIRECTIONS}
    counts = Counter(tuple(sorted((a, b, a ^ b))) for a, b in planes)
    if not any(set(p).intersection(q) for p, q in combinations(counts, 2)):
        return False
    if not any(odd.values()):
        return all(m % 2 == 0 for m in counts.values())
    for kernel in KERNELS:
        sets = [odd[u] for u in kernel if odd[u]]
        if not sets:
            continue
        if len(sets) == 2 and sets[0] == sets[1] and len(sets[0]) == 4:
            continue
        if len(sets) != 4 or any(len(s) != 3 for s in sets):
            return False
        if reduce(set.symmetric_difference, sets):
            return False
    return True


def kernel_words(missing):
    """Order by adjoining the least new binary word as the next basis vector."""
    labels = [i for i in range(16) if i not in missing]
    words = [0]
    for u in range(2048):
        if u.bit_count() % 2 or u in words:
            continue
        if not reduce(xor, (x for j, x in enumerate(labels) if u >> j & 1), 0):
            words += [v ^ u for v in words]
    assert len(set(words)) == len(words) == 64
    assert all(words[u ^ v] == words[u] ^ words[v] for u in range(64)
               for v in range(64))
    return words


def columns(degree):
    return [sum(1 << x for x in range(64) if x & m == m)
            for m in range(1, 64) if m.bit_count() <= degree]


def restricted_basis(cols, mask):
    """Separate a basis of evaluations on mask and a basis vanishing there."""
    pivots = {}
    kernel = []
    for col in cols:
        while col & mask:
            i = (col & mask).bit_length() - 1
            if i not in pivots:
                pivots[i] = col
                break
            col ^= pivots[i]
        else:
            assert col
            kernel.append(col)
    return pivots, kernel


# The first entry counts copies of the trivial character. Further entries
# are nonzero character masks, repeated to indicate multiplicity.
CUTS = [
    [(3, 1, 4, 8, 26, 32, 32, 43, 60), (2, 1, 2, 16, 51),
     (2, 2, 8, 21, 63), (3, 2, 4, 9, 21, 26), (3, 1, 6, 8, 21, 26),
     (2, 16, 21, 26, 63), (2, 16, 32, 51, 60, 63),
     (4, 1, 8, 16, 26, 32, 32, 60, 63)],
    [(2, 2, 4, 8, 16), (1, 27, 45, 54)],
]


def projection_test(missing, cuts):
    words = kernel_words(missing)
    weight = [w.bit_count() for w in words]
    mask = sum(1 << i for i, w in enumerate(weight) if w == 4)
    assert min(weight[1:]) == 4 and max(weight) <= 10
    pivots, kernel = restricted_basis(columns(2), mask)
    assert len(pivots) == 20
    assert kernel == [sum(1 << i for i, w in enumerate(weight) if w % 4)]
    assert len(restricted_basis(columns(1), kernel[0])[0]) == 6

    pivots, kernel = restricted_basis(columns(3), mask)
    f = 0
    while (f ^ mask) & mask:
        f ^= pivots[((f ^ mask) & mask).bit_length()-1]
    pool = [f]
    for v in kernel:
        pool += [x ^ v for x in pool]
    assert len(pool) == len(set(pool)) and all((x & mask) == mask for x in pool)
    active = [u for u in range(1, 64) if weight[u] != 4]
    # For each cut tabulate the maximum contribution when F(u) is zero
    # or one. Negative coefficients use the lower endpoint.
    def prepare(cut):
        copies, *others = cut
        assert copies > 0 and all(0 < i < 64 for i in others)
        rhs = 39*copies - 9*len(others)
        table = []
        for u in active:
            c = copies + sum(1-2*bit(u, v) for v in others)
            k = (weight[u]-6)//2
            table.append(tuple(c*((k+j)**2 if c >= 0 else (k+j) % 2)
                               for j in (0, 1)))
        return rhs, table

    def passes_cut(poly, test):
        rhs, table = test
        return sum(row[poly >> u & 1] for u, row in zip(active, table)) >= rhs

    counts = [len(pool)]
    for group in [[(1,)], [(1, v) for v in range(1, 64)], cuts]:
        for cut in group:
            test = prepare(cut)
            pool = [p for p in pool if passes_cut(p, test)]
        counts.append(len(pool))
    print("Omitted labels", missing, "weight-four directions", mask.bit_count(),
          "cubic counts", counts)
    return counts


def dependent_quadruple():
    assert projection_test([0, 1, 2, 4, 8], CUTS[0]) == [65536, 57364, 832, 0]
    assert projection_test([0, 1, 2, 3, 4], CUTS[1]) == [32768, 26012, 728, 0]


def binary_rank(vectors):
    basis = {}
    for x in vectors:
        while x:
            i = x.bit_length()
            if i not in basis:
                basis[i] = x
                break
            x ^= basis[i]
    return len(basis)


def disjoint_planes():
    nonzero = range(1, 128)
    planes = [(a, b, a ^ b) for a, b in combinations(nonzero, 2) if b < a ^ b]
    assert len(planes) == 2667
    # Bit masks on the 127 directions, with bit zero left unused.
    support = [sum(bit(v, u) << u for u in nonzero) for v in range(128)]
    kernels = [sum(1 << u for u in h) for h in KERNELS]
    active = [support[a] | support[b] for a, b, _ in planes]
    assert min(sum((k & t).bit_count() for k in kernels) for t in active) == 20
    points = [sum(1 << v for v in plane) for plane in planes]
    labels = [[a*bit(b, u) ^ b*bit(a, u) for u in range(128)]
              for a, b, _ in planes]
    # Odd and even refer to half the multiplicity. Omit unforced even blocks.
    groups = {tag: [[] for _ in range(64)] for tag in 'OE'}
    for i, t in enumerate(active):
        for l in nonzero:
            for tag, change in [('O', t & ~support[l]), ('E', t & support[l])]:
                counts = [(k & change).bit_count() for k in kernels]
                if max(counts) <= 2:
                    used = sum(1 << j for j, n in enumerate(counts) if n)
                    groups[tag][used].append((i, l, change))
    assert [sum(map(len, groups[tag])) for tag in 'OE'] == [15252, 1873]
    records, allowed, last = {}, {}, {}
    for tag in 'OE':
        order = sorted(range(64), key=int.bit_count, reverse=True)
        rows = [(m, *row) for m in order for row in groups[tag][m]]
        records[tag] = rows
        for free in range(64):
            available = [j for j, (m, *_) in enumerate(rows) if m & free == m]
            allowed[tag, free] = available
            by_slope = [[] for _ in range(128)]
            for j in available:
                by_slope[rows[j][2]].append(j)
            last[tag, free] = by_slope

    def tests(size):
        return [tuple(u for u in nonzero if not any(bit(x, u) for x in group))
                for group in combinations(SLOPES, size)]

    spaces = {size: tests(size) for size in (1, 2, 3)}
    expected = {'OOOOOO': (1064, 184), 'EOOOO': (9120, 168),
                'OOOO': (17008, 60), 'EEOO': (1608, 152),
                'EOO': (8460, 56), 'OO': (2250, 16)}
    special = []
    for pattern, size in [('OOOOOO', 1), ('EOOOO', 1), ('OOOO', 2),
                          ('EEOO', 1), ('EOO', 2), ('OO', 3)]:
        histogram = Counter()

        def test(chosen, taken):
            costs = [0]
            for u in nonzero:
                forced = [labels[i][u] for i, t in chosen if t >> u & 1]
                costs.append(max(0, 4*binary_rank(forced)-2*len(forced)))
            largest = max(sum(costs[u] for u in h) for h in spaces[size])
            histogram[largest] += 1
            if largest <= (3-size)*(128 >> size)+20:
                assert pattern == 'OO'
                special.append((chosen, taken, costs))

        def visit(start, free, taken, remaining, chosen):
            pos = len(chosen)
            tag = pattern[pos]
            final = pos+1 == len(pattern)
            candidates = last[tag, free][remaining] if final else allowed[tag, free]
            for j in candidates:
                if j < start:
                    continue
                m, i, l, change = records[tag][j]
                if points[i] & taken:
                    continue
                new = chosen + [(i, change)]
                if final:
                    test(new, taken | points[i])
                else:
                    visit(j+1 if pattern[pos+1] == tag else 0, free ^ m,
                          taken | points[i], remaining ^ l, new)

        visit(0, 63, 0, reduce(xor, SLOPES), [])
        assert (sum(histogram.values()), min(histogram)) == expected[pattern]
        print(pattern, sum(histogram.values()), "maximum costs", sorted(histogram.items()),
              flush=True)
    assert len(special) == 24
    # One quartet with zero total slope. Try all enlargements of its
    # slope-difference span to a plane distinct from the polar plane.
    seen = sum(1 << u for u in DIRECTIONS)
    quartets = [(i, t & ~s) for i, t in enumerate(active)
                for j, s in enumerate(active) if i != j and not t & ~s & seen]
    assert len(quartets) == 5882
    total = 0
    for chosen, taken, costs in special:
        # Two forced labels are independent. A third distinct nonzero
        # label increases the rank unless it is their sum.
        (a, s), (b, t) = chosen
        sums = [(labels[a][u] if s >> u & 1 else 0)
                ^ (labels[b][u] if t >> u & 1 else 0) for u in range(128)]
        limits = [(sum(1 << u for u in h), (20-sum(costs[u] for u in h))//4)
                  for h in spaces[3]]
        limits.sort(key=lambda pair: pair[1])
        independent = [sum(1 << u for u in nonzero if row[u] != sums[u])
                       for row in labels]
        for i, change in quartets:
            if points[i] & taken:
                continue
            extra = change & independent[i]
            assert any((extra & h).bit_count() > limit for h, limit in limits)
            total += 1
    assert total == 105432
    print("Quartet tests", total)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    dependent_quadruple()
    disjoint_planes()
    shapes = normalize()
    assert len(shapes) == 21840 and shapes == orbit()
    print("Normalized lists", len(shapes), "in one orbit")
    slopes = BASIS + list(EXTRA)
    words = [sum(((x & u).bit_count() % 2) << i
                 for i, x in enumerate(slopes)) for u in range(128)]
    counts = Counter(w.bit_count() for w in words[1:])
    assert counts == {3: 12, 4: 26, 5: 28, 6: 24, 7: 20, 8: 13, 9: 4}
    print("Affine weights", sorted(counts.items()))
    spaces = []
    for group in combinations(range(11), 5):
        if reduce(xor, (slopes[i] for i in group)):
            continue
        mask = sum(1 << i for i in group)
        kernel = [u for u in range(1, 128) if not words[u] & mask]
        assert len(kernel) == 7
        assert Counter(words[u].bit_count() for u in kernel) == {3: 4, 4: 3}
        restrictions = {sum(((x & u).bit_count() % 2) << i
                            for i, u in enumerate(kernel)) for x in slopes}
        assert len(restrictions - {0}) == 6
        spaces.append(set(kernel))
    assert len(spaces) == 6
    assert Counter(len(a & b) for a, b in combinations(spaces, 2)) == {1: 12, 0: 3}
    uses = Counter(u for space in spaces for u in space)
    assert Counter((words[u].bit_count(), m) for u, m in uses.items()) == {
        (3, 2): 12, (4, 1): 18}
    print("Six kernels, twelve shared directions and eighteen private directions")
    pairs = []
    for v in range(1, 128):
        for c in range(1, 128):
            if c >= (c ^ v):
                continue
            if all((v & u).bit_count() % 2 or not (c & u).bit_count() % 2
                   for u in uses):
                pairs.append((v, c))
    assert pairs == [(24, 8), (36, 4), (87, 2), (107, 1)]
    print("Possible defects", pairs)
    assert set(uses) == set(DIRECTIONS)
    assert {frozenset(h) for h in spaces} == {frozenset(h) for h in KERNELS}
    doubled = [(1, 2), (4, 8), (16, 32), (64, 1), (2, 4), (8, 16)] * 2
    disjoint = [(1, 2), (4, 8), (16, 32), (64, 5), (9, 17), (6, 33)]
    assert len({v for a, b in disjoint for v in (a, b, a ^ b)}) == 18
    assert not passes(disjoint * 2)
    assert passes(doubled)
    assert passes([(b, a ^ b) for a, b in reversed(doubled)])
    assert not passes([(1, 2)] * 12)
    assert not passes(doubled[:-1] + [(16, 32)])
    # Replace two pairs by four different planes on a common point.
    # Their second factors sum to zero, hence their wedge sum vanishes.
    mixed = doubled[:4]*2 + [(1, x) for x in (2, 4, 8, 14)]
    assert not passes(mixed)
    print("Plane tests passed")


if __name__ == "__main__":
    main()
