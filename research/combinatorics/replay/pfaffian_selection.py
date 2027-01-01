"""Exact local checks of S6-S9 in THETA_SELECTION.md, without prime data."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, prod

from pfaffian_distance import rank, rows, wedge


def cuts(d, h, j):
    """Count all ordered j-tuples of cuts by dimension and nullity on the kernel."""
    law = Counter({(d, h): 1})
    for _ in range(j):
        step = Counter()
        for (u, r), count in law.items():
            w = count << (d-u)  # lifts of each next restricted covector
            step[u, r] += w
            if u > r:
                step[u-1, r+1] += w*((1 << (u-r))-1)
            if r:
                step[u-1, r-1] += w*((1 << u)-(1 << (u-r)))
        law = step
    assert sum(law.values()) == 1 << (d*j)
    return law


def nullities(d):
    """Border by one uniform row, counting choices on and off the radical."""
    law = Counter({0: 1})
    for u in range(d):
        step = Counter()
        for h, count in law.items():
            step[h+1] += count << (u-h)
            if h:
                step[h-1] += count*((1 << u)-(1 << (u-h)))
        law = step
    assert sum(law.values()) == 1 << comb(d, 2)
    return law


def predict(d, j, u, r):
    # Predict the nonsingularity bit given a u-space of nullity r.
    if j == 1:
        if u == d:
            return F(r == 0)
        return F(15, 28) if r == 1 else F(0)
    if d == 2:
        return F(r == 0) if u == d else F(1, 2)
    n, m = 1 << d, 1 << u
    planes = (m-1)*(m-2)//6
    ones = (m-(1 << r))*m//12
    y = planes*(1+F(n-4, 2*(n-1)*(n-2)))-2*ones
    p = F(1, 1 << j)
    slope, shift = (F(1, 9), (1-F(3, n-1))/140) if j == 2 else (6*p/19, 0)
    sign = slope*(4*y/(n*p))+shift
    return (1-max(-1, min(1, sign)))/2


def check_tables():
    q = {}
    for a in range(1, 13):
        d = 2*a
        prior = nullities(d)
        prob = F(prior[0], sum(prior.values()))
        assert prob == prod(1-F(1, 1 << k) for k in range(1, d, 2))
        for j in range(1, 13):
            total = 1 << (d*j)
            joint = Counter()
            good = cuts(d, 0, j)
            for h, mass in prior.items():
                law = cuts(d, h, j)
                risk = 0
                for state, count in law.items():
                    joint[state] += mass*count
                    risk += 2*count*(predict(d, j, *state)-int(h == 0))**2
                # A rational substitute is used for the one-cut predictor.
                bound = F(7, 16) if j == 1 else (
                    F(243, 500) if j == 2 else F(1, 2)-F(3, 19*4**j))
                assert risk <= bound*total, (a, h, j, risk/total, bound)
            # Conditional on the cuts and the restricted matrix, independent
            # completions are nonsingular with this posterior probability.
            val = sum(2*F(s, total)*prob*(1-F(s*prior[0], joint[key]))
                      for key, s in good.items())
            q[a, j] = val
            assert val > q.get((a, j-1), 0)
            x = F(1, 4**a)
            if j == 1:
                assert val == (1-x)*prob
            if j == 2:
                assert val == prob*(F(9, 8)-5*x/8-x*x/2)
            if a == 2:
                assert val == (35*(1-F(1, 4**j))+28*(1-F(1, 16**j)))/128
            if a > 1:
                assert val > (1-x)*(1-2*x)*q[a-1, j]
        if a <= 3:
            print(f"order {a}: q1={q[a, 1]} q2={q[a, 2]} q3={q[a, 3]}")
    print("Cut laws, predictors and thresholds passed for all orders and steps 1-12")
    for j in range(1, 13):
        best = max(range(1, 13), key=lambda a: q[a, j])
        assert best == (12 if j == 1 else 2 if j == 2 else 1)
    assert [q[2, j] for j in (1, 2, 3)] == [F(105, 256), F(3885, 8192),
                                              F(63945, 131072)]
    assert q[2, 3] < q[1, 3]


def check_four():
    # Directly enumerate kernels in dimension four and the signed plane sum.
    planes = [(x, y) for x, y in combinations(range(1, 16), 2) if y < x ^ y]
    assert len(planes) == 35
    for form in range(64):
        h = 4-rank(rows(form, 4))
        for j in (1, 2, 3):
            law = Counter()
            sums = []
            for u in range(1 << (4*j)):
                fs = [(u >> (4*i)) & 15 for i in range(j)]
                kernel = [x for x in range(16)
                          if all((x & f).bit_count() % 2 == 0 for f in fs)]
                radical = [x for x in kernel if all(
                    (wedge(x, y, 4) & form).bit_count() % 2 == 0 for y in kernel)]
                law[len(kernel).bit_length()-1, len(radical).bit_length()-1] += 1
                sums.append(sum(36-70*((wedge(x, y, 4) & form).bit_count() % 2)
                                for x, y in planes if x in kernel and y in kernel))
            assert law == cuts(4, h, j)
            if h in (0, 2):
                p = F(1, 2**j)
                factor = F(4, 35*16*p)
                mean = factor*sum(sums)/len(sums)
                assert mean == (-p if h == 0 else p)
                var = factor**2*sum(x*x for x in sums)/len(sums)-mean**2
                c = F(3, 5) if not h else F(51, 5)
                assert var <= c*p*(1-p)+F(8, 3)*(1-p)*(1-2*p)
    print("All 64 four-space forms and ordered cuts through j=3 passed")


def check_padding():
    failures = 0
    for x in range(16):
        for y in range(16):
            seen = set()
            for d in range(64):
                data = [2 | x << 2, 1 | y << 2] + [
                    (v << 2) | ((x >> i) & 1) | (((y >> i) & 1) << 1)
                    for i, v in enumerate(rows(d, 4))]
                corrected = d ^ wedge(x, y, 4)
                seen.add(corrected)
                assert rank(data) == 2+rank(rows(corrected, 4))
                failures += (rank(data) == 6) != (rank(rows(d, 4)) == 4)
            assert len(seen) == 64
    assert failures == 6720
    print(f"16384 Schur complements, {failures} errors if correction omitted")


def subspaces(d):
    """Start at zero and adjoin each possible new direction to each span."""
    layer = {frozenset({0})}
    for _ in range(d+1):
        yield layer
        layer = {space.union(x ^ v for x in space)
                 for space in layer for v in range(1, 1 << d) if v not in space}


def check_affine():
    # Fibres of the restrictions to all planes and all hyperplanes.
    tests = []
    spaces = list(subspaces(4))
    for u in (2, 3):
        for space in spaces[u]:
            pairs = [wedge(x, y, 4) for x, y in combinations(space, 2)]
            label = [tuple((m & p).bit_count() & 1 for p in pairs) for m in range(64)]
            tests.append((u, label))
    bits = [rank(rows(m, 4)) == 4 for m in range(64)]
    maxima = {2: F(0), 3: F(0)}
    count = 0
    for d, layer in enumerate(subspaces(6)):
        if d == 6:
            break
        for direction in layer:
            unseen = set(range(64))
            while unseen:
                x = min(unseen)
                flat = [x ^ v for v in direction]
                unseen.difference_update(flat)
                count += 1
                losses = Counter()
                for u, label in tests:
                    sizes = Counter(label[m] for m in flat)
                    ones = Counter(label[m] for m in flat if bits[m])
                    # Fibre sizes are powers of two dividing 64.
                    losses[u] += sum(2*n*(sizes[z]-n)*(64//sizes[z])
                                     for z, n in ones.items())
                for u in (2, 3):
                    risk = F(losses[u], 64*len(flat)*len(spaces[u]))
                    maxima[u] = max(maxima[u], risk)
    assert maxima == {2: F(17, 35), 3: F(2, 5)}
    print(f"{count} proper affine sets, maximal risks {maxima}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_tables()
    check_four()
    check_padding()
    check_affine()
