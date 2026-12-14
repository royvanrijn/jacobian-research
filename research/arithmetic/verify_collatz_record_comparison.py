"""Exact comparisons of Collatz record conventions. Run with Python 3."""
from math import isqrt
from random import Random

from verify_collatz_integer_budget import initial_threshold, transition


def bill(path):
    """Minimum for one uninterrupted record, including the last step."""
    base = threshold = initial_threshold(path[0])
    edges = []
    w = 0
    bound = None
    for i, x in enumerate(path[:-1]):
        weight = threshold//base
        y, nxt, a, b = transition(x, threshold)
        assert y == path[i+1]
        loss = b - a*(nxt//threshold)
        assert 0 < loss <= b
        limit = w + weight*(b//loss)
        bound = limit if bound is None else min(limit, bound)
        w += weight
        edges.append((a, b))
        threshold = nxt
    assert edges
    c = 1
    for a, b in reversed(edges[:-1]):
        c = (c*b+a-1)//a
    assert c >= w and (c == w) == (w <= bound)
    if 3*w <= min(path[:-1]):
        assert c == w
    # A direct forward run at both sides of the computed threshold.
    for units in (c-1, c):
        left = units
        for a, b in edges:
            if not left:
                break
            left = left*a//b
        else:
            assert units == c
            continue
        assert units == c-1
    return c, w


def path_to(b, y):
    path = [b]
    while b > y:
        assert len(path) < 10000
        b = (3*b+1)//2 if b % 2 else b//2
        path.append(b)
    return path


def both(path):
    cost, w = bill(path)
    pooled = anchor = 0
    for i, x in enumerate(path[1:], 1):
        if x < path[anchor]:
            pooled += bill(path[anchor:i+1])[0]
            anchor = i
    assert anchor == len(path)-1
    return cost, w, pooled


def small():
    excess = [0, 0]
    for b in range(2, 4097):
        path = path_to(b, 1)
        j = next(i for i, x in enumerate(path) if x < b)
        first = bill(path[:j+1])
        c, w, q = both(path)
        excess[0] += first[0] > first[1]
        excess[1] += c > w
        if b in (3, 6, 27, 79, 871):
            print(b, "first", first, "to 1 (carry, weight, reset)", (c, w, q))
        if b == 3:
            assert first == (17, 16)
        if b == 6:
            assert (c, w, q) == (6, 6, 19)
    print("strict excesses at first descent and at 1", excess)


def square_roots():
    rng = Random(404)
    failures = {}
    for d in (16, 24, 32, 48, 64, 96):
        exact = more = less = 0
        for _ in range(2000):
            b = rng.randrange(1 << d, 2 << d)
            path = path_to(b, isqrt(b))
            c, w, q = both(path)
            if c != w:
                failures[b] = (path[-1], len(path)-1, w, c, q)
            exact += c == w
            more += q > c
            less += q < c
        print("d", d, "exact, reset dearer, reset cheaper", exact, more, less)
    print("exceptions (last, steps, weight, carry, reset)", failures)
    assert failures == {91463: (244, 194, 406154, 406156, 968818),
                        113383: (289, 137, 1099441, 1099449, 677632)}


def compare(b, d):
    # ceil(2 log2 d) = bit length of d^2-1.
    m = d - (d*d-1).bit_length()
    x = bottom = b
    numerator = low = 1
    for i in range(1, m+1):
        odd = x % 2
        numerator *= 1+2*odd
        low *= 2
        x = ((1+2*odd)*x+odd)//2
        assert (numerator < low) == (x < bottom)
        if x < bottom:
            bottom = x
            low = numerator
        # The largest r with 2^r * minimum <= start determines all hits.
        assert (b//bottom).bit_length() == ((1 << i)//low).bit_length()


def coupling():
    total = 0
    for d in range(12, 19):
        for b in range(1 << d, 2 << d):
            compare(b, d)
            total += 1
    rng = Random(404)
    for d in (24, 32, 48, 64, 96, 128):
        for _ in range(500):
            compare(rng.randrange(1 << d, 2 << d), d)
    print("gain checks", total, "exhaustive and 3000 sampled")


if __name__ == "__main__":
    small()
    square_roots()
    coupling()
