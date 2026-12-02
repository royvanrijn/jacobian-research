#!/usr/bin/env python3
"""Sparse digit-tree lower bounds for affine primary catalogues."""

import argparse
import random
import struct
from math import gcd, isqrt, prod


def build_trie(points, radices):
    root = {}
    modulus = prod(radices)
    for a, b in points:
        if not (0 <= a < modulus and 0 <= b < modulus):
            raise ValueError("affine point outside the upper ring")
        node = root
        for radix in radices[:-1]:
            a, d = divmod(a, radix)
            b, e = divmod(b, radix)
            key = (d, e)
            if key not in node:
                node[key] = {}
            node = node[key]
        node[(a, b)] = None
    return root


def subtree_bound(node, radices, depth, parameter):
    """None marks a witnessed leaf. Absent children are not stored."""
    if node is None:
        return 1
    radix = radices[depth]
    if len(node) == 1:
        return subtree_bound(next(iter(node.values())), radices, depth + 1, parameter)
    best = {}
    for (d, e), child in node.items():
        digit = (d + parameter * e) % radix
        count = subtree_bound(child, radices, depth + 1, parameter)
        if count > best.get(digit, 0):
            best[digit] = count
    return sum(best.values())


def profile(points, radices):
    trie = build_trie(points, radices)
    return [subtree_bound(trie, radices, 0, u) for u in range(max(radices))]


def exact_profile(points, modulus):
    observed = set(points)
    if any(not (0 <= a < modulus and 0 <= b < modulus) for a, b in observed):
        raise ValueError("affine point outside the upper ring")
    # Each period is a p-power, so the common period is their maximum.
    period = max((modulus // gcd(b, modulus) for _, b in observed), default=1)
    return [len({(a + u*b) % modulus for a, b in observed}) for u in range(period)]


def read_points(path, binary):
    if binary:
        pair = struct.Struct("<II")
        with open(path, "rb") as source:
            while block := source.read(pair.size * 65536):
                if len(block) % pair.size:
                    raise ValueError("partial binary affine point")
                yield from pair.iter_unpack(block)
    else:
        with open(path, encoding="ascii") as source:
            for line in source:
                values = line.split()
                if len(values) != 2:
                    raise ValueError("expected two coordinates per affine point")
                yield tuple(map(int, values))


def check_small_cases():
    p = 41
    example = [(a, b) for a in range(1, p) for b in (0, 1)] + [(0, 2)]
    assert profile(example, [p]) == [p] * p
    rng = random.Random(404)
    saw_strict_improvement = False
    for p in (2, 3, 5):
        order = p**3
        for _ in range(40):
            points = {(rng.randrange(order), rng.randrange(order)) for _ in range(27)}
            fine = profile(points, [p, p, p])
            grouped = profile(points, [p * p, p])
            exact = profile(points, [order])
            reduced = exact_profile(points, order)
            for u, size in enumerate(exact):
                assert size == len({(a + u * b) % order for a, b in points})
                assert size == reduced[u % len(reduced)]
                assert fine[u % p] <= grouped[u % (p * p)] <= size
                saw_strict_improvement |= fine[u % p] < grouped[u % (p * p)]
    assert saw_strict_improvement
    assert profile([], [3, 3]) == [0] * 3
    assert profile([(2, 2), (2, 2)], [3, 3]) == [1] * 3
    try:
        profile([(9, 0)], [3, 3])
    except ValueError:
        pass
    else:
        raise AssertionError("an out-of-range catalogue point was accepted")
    print("Toy planes, exact coarse branching, coalescence and invalid input checks passed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalogues", nargs="*", help="one or two files of affine pairs")
    parser.add_argument("--prime", type=int, default=41)
    parser.add_argument("--blocks", default="1,1,1,1")
    parser.add_argument("--binary32", action="store_true", help="packed little-endian uint32 pairs")
    parser.add_argument("--exact", action="store_true", help="evaluate all effective parameter classes directly")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        check_small_cases()
    if not args.catalogues and args.self_test:
        return
    if not 1 <= len(args.catalogues) <= 2:
        parser.error("pass one catalogue or two disjoint catalogues")
    p = args.prime
    if p < 2 or any(p % u == 0 for u in range(2, isqrt(p) + 1)):
        parser.error("prime must be prime")
    blocks = list(map(int, args.blocks.split(",")))
    if any(w < 1 for w in blocks):
        parser.error("each block length must be positive")
    radices = [p**w for w in blocks]
    order = prod(radices)
    bounds = []
    for path in args.catalogues:
        points = read_points(path, args.binary32)
        bounds.append(exact_profile(points, order) if args.exact else profile(points, radices))
    period = max(map(len, bounds))
    print(f"Certified over {period} parameter classes in upper order {order}.")
    for path, values in zip(args.catalogues, bounds, strict=True):
        print(f"{path}: minimum {min(values)}, maximum {max(values)}")
    if len(bounds) == 2:
        first, second = bounds
        smallest = min(first[u % len(first)] + second[u % len(second)] for u in range(period))
        print(f"Minimum complementary sum {smallest}; threshold {order + 1}")


if __name__ == "__main__":
    main()
