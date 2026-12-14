"""Finite Collatz merger audits. No time cutoff certifies permanent survival."""

import argparse
from fractions import Fraction
from math import gcd


def run(x, h):
    k = 0
    for _ in range(h):
        k += x & 1
        x = (3*x + 1)//2 if x & 1 else x//2
    return x, k


def ancestors(z, depth, limit=None):
    """Include the empty word. At z=0 the even chain is allowed."""
    stack = [(z, 0, 0)]
    while stack:
        y, d, j = stack.pop()
        yield y, d, j
        if d < depth:
            stack.append((2*y, d+1, j))
            if y % 3 == 2 and (limit is None or j < limit):
                stack.append(((2*y-1)//3, d+1, j+1))


def survivors(depth):
    """Read low input bits first. Compare (slope, constant) as integers."""
    level = {0}
    yield level
    for h in range(1, depth+1):
        next_level = set()
        for low in level:
            for p in (low, low + (1 << (h-1))):
                z, k = run(p, h)
                if all(((1 << d)*3**(k-j), s) >= (1 << h, p)
                       for s, d, j in ancestors(z, h, k)):
                    next_level.add(p)
        yield next_level
        level = next_level


def visitor(b, budget):
    """First native clock in [0,budget] with visitor clock at most budget."""
    for h in range(budget+1):
        z, k = run(b, h)
        for y, d, j in ancestors(z, budget):
            if y < b:
                assert 0 < y and run(y, d) == (z, j)
                return h, k, z, y, d, j
    return None


def audit(depth):
    # Independent forward dictionary. At each depth enumerate ALL source
    # residues, including the ones pruned in previous levels.
    earliest = {}
    totals = []
    tests = 0
    for h, level in enumerate(survivors(depth)):
        size = 1 << h
        targets = [run(p, h) for p in range(size)]
        for p, (z, k) in enumerate(targets):
            assert 0 <= z < 3**k
            earliest.setdefault((k, z), (size, p))
        direct = set()
        for p, (z, k) in enumerate(targets):
            for j in range(k+1):
                q, r = divmod(z, 3**j)
                if (j, r) in earliest:
                    stride, low = earliest[j, r]
                    if (stride*3**(k-j), low + stride*q) < (size, p):
                        break
            else:
                direct.add(p)
        assert direct == level
        for p in direct:
            z, k = targets[p]
            for u in (1, 2):
                x = p + size*u
                assert run(x, h) == (z + 3**k*u, k)
                assert all(y >= x for y, _, _ in ancestors(z + 3**k*u, h))
                tests += 1
        totals.append(len(level))
    print("surviving cylinders from depth 0", totals)
    print("full deadline tests on surviving lifts", tests)


def log_bounds(den):
    x = Fraction(1, den)
    lo = 2*sum(x**(2*i+1)/(2*i+1) for i in range(48))
    return lo, lo + 2*x**97/(97*(1-x*x))


def audit_gaps():
    a, b = log_bounds(3)
    c, d = log_bounds(2)
    for bits, h, p, q in [
        (64, 5_500_000_000, 6586818670, 10439860591),
        (70, 32_000_000_000, 65470613321, 103768467013),
        (73, 100_000_000_000, 65470613321, 103768467013),
    ]:
        assert gcd(p, q) == 1 and h < q
        error = max(abs(q*a-p*d), abs(q*b-p*c))
        assert (c-h*error)/q > Fraction(h, 3*2**bits)
        print("gap certified from bit threshold 2^", bits, "through", h)

    gaps = [min(abs(i*a-j*c) - i*(b-a) - j*(d-c)
                for i in range(cap+1) for j in range(cap+1) if i or j)
            for cap in range(1, 9)]
    trials = 0
    for x in range(256, 512):
        for h in range(9):
            z, k = run(x, h)
            for cap in range(h, 9):
                assert not cap or gaps[cap-1] > Fraction(cap, 3*x)
                actual = symbolic = False
                for s, length, j in ancestors(z, cap):
                    actual |= s < x
                    symbolic |= (3**j << h, -s) > (3**k << length, -x)
                assert actual == symbolic
                trials += 1
    print("two-clock equivalences", trials)


def audit_cuts():
    # Check that extending the meeting date with the same suffix of
    # forward steps duplicates a cut map, even with negative clock gap.
    count = 0
    for b in range(1, 65):
        for h in range(7):
            z, k = run(b, h)
            for s, d, j in ancestors(z, 9):
                r = j-k
                if r <= 0 or s % 2 == 0:
                    continue
                assert run(s, d) == (z, j)
                gap = Fraction(2)**(d-h)
                for extra in (0, 1, 3):
                    v, a = run(b, h+extra)
                    assert run(s, d+extra) == (v, j+a-k)
                    # Add 3^r * 2^(h+extra) to the ternary source
                    # so both translated inputs are ordinary integers.
                    delta = 1 << (h+extra)
                    u = s + int(gap*delta)
                    assert run(b + 3**r*delta, h+extra) == run(u, d+extra)[:1] + (a,)
                    assert run(u, d+extra) == (v+3**(r+a), j+a-k)
                    count += 1
    print("translated cut identities", count)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--depth", type=int, default=13)
    parser.add_argument("--start", type=int)
    args = parser.parse_args()
    if args.depth < 0 or (args.start is not None and args.start < 1):
        parser.error("use nonnegative depth and a positive start")
    if args.start is not None:
        print("native steps, odds, endpoint, visitor, visitor steps, visitor odds")
        print(visitor(args.start, args.depth) or "no visitor within these clocks")
    else:
        audit(args.depth)
        audit_cuts()
        audit_gaps()
        assert visitor(1, 12) is None
        assert run(15, 6) == run(14, 6) and run(15, 6)[0] == 20
        assert all(run(15, i)[0] >= 15 for i in range(7))
        for b in (15, 27, 207):
            print(b, visitor(b, 12))
