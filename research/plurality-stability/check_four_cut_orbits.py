#!/usr/bin/env python3
"""Integer orbit comparisons and rational exponential bounds in FOUR_CUT_ORBITS.md.

Run with Python 3.12. All inputs are below. No numerical libraries.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


LABELS = range(4)
B = ((-3, -2, -4), (1, -2, 0), (1, 2, 0), (1, 2, 4))


def matrix(pi, sign):
    # The bilinear form for sign * <x, y_pi>, in gap coordinates, times 4.
    out = []
    for i, j in product(range(3), repeat=2):
        v = sign * sum(B[k][i] * B[pi[k]][j] for k in LABELS)
        require(v % 4 == 0, "matrix scale")
        out.append(v // 4)
    return tuple(out)


def terms(p, q, u, v):
    rows = [matrix(pi, sign)
            for i, j, sign in ((p, u, -1), (q, v, -1), (p, v, 1), (q, u, 1))
            for pi in permutations(LABELS) if pi[i] == j]
    require(len(rows) == 24, "orbit size")
    # Mean of the exponents before multiplication by the radial parameter.
    for i, j in product(range(3), repeat=2):
        require(sum(t[3*i+j] for t in rows) ==
                -2 * (B[p][i]-B[q][i]) * (B[u][j]-B[v][j]), "linear term")
    return rows


def dominates(y, x):
    return all(b >= a for b, a in zip(y, x, strict=True))


def match(xs, ys):
    # Assign every baseline row to a distinct dominating row by augmenting paths.
    adj = [[j for j, y in enumerate(ys) if dominates(y, x)] for x in xs]
    owner = {}

    def add(i, seen):
        for j in adj[i]:
            if j in seen:
                continue
            seen.add(j)
            if j not in owner or add(owner[j], seen):
                owner[j] = i
                return True
        return False

    if not all(add(i, set()) for i in range(len(xs))):
        return False
    require(sorted(owner) == list(range(len(ys))), "target coverage")
    require(sorted(owner.values()) == list(range(len(xs))), "source coverage")
    require(all(dominates(ys[j], xs[i]) for j, i in owner.items()), "bad match")
    return True


def check_orbits():
    xs = terms(0, 3, 0, 3)
    special = terms(0, 1, 0, 1)
    singles = pairs = skipped = 0
    for p, q, u, v in product(LABELS, repeat=4):
        ys = terms(p, q, u, v)
        if p == q and u == v:
            skipped += 1
            continue
        if match(xs, ys):
            singles += 1
            continue
        require(Counter(ys) == Counter(special), "unexpected exception")
        a, b = xs[7], xs[23]
        c, d = special[7], special[12]
        require(dominates(d, a) and dominates(d, b), "pair maximum")
        require(all(w + z >= x + y for x, y, w, z in zip(a, b, c, d, strict=True)),
                "pair sum")
        require(match([x for i, x in enumerate(xs) if i not in (7, 23)],
                      [y for j, y in enumerate(special) if j not in (7, 12)]),
                "remaining 22 rows")
        pairs += 1
    require((singles, pairs, skipped) == (238, 2, 16), "orbit counts")
    print("orbit comparisons:", singles, "single matches,", pairs, "paired,", skipped,
          "both antipodal labels repeated")
    # Negative control. Two repeated labels can invalidate the comparison.
    require(not match(xs, terms(0, 0, 1, 1)), "unexpected matching")


def exp_neg(t):
    # Enclose exp(-t) by reciprocating bounds on exp(t).
    require(0 <= t <= 7, "Taylor range")
    term = total = Q(1)
    for k in range(1, 33):
        term *= t / k
        total += term
    return 1 / (total + term*t/33 / (1 - t/34)), 1 / total


def check_radial():
    require(exp_neg(Q(6, 5))[0] > Q(2, 7), "endpoint B(2)")
    upper = Q(0)
    for i in range(6*32, 16*32):
        lo, hi = Q(i, 32), Q(i+1, 32)
        pos = Q(5, 4)*hi*(hi+1)*exp_neg(3*lo/10 - 9/lo)[1]
        neg = lo**2*(1 + 1/(hi+1))*exp_neg(hi/2 - Q(6, 5) - 9/hi)[0]
        upper = max(upper, pos-neg)
    require(upper < 13, "radial comparison")
    require(340 * exp_neg(Q(48, 10) - Q(9, 16))[1] < 13, "tail")
    print("radial comparison: 320 rational intervals and the tail, upper bound 13")


if __name__ == "__main__":
    check_orbits()
    check_radial()
