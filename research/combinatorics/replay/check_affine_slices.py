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
    if not any(odd.values()):
        counts = Counter(tuple(sorted((a, b, a ^ b))) for a, b in planes)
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


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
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
