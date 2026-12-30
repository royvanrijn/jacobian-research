"""Exact controls for LEHMER_E8_EXCEPTIONAL.md at the first prime, 23."""
from collections import Counter, defaultdict
from itertools import product

from check_lehmer_e8_pairs import dot, vectors
from check_lehmer_e8_sharing import line, octic


def check(ok):
    if not ok:
        raise ArithmeticError("failed exceptional block check")


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def bar(x):
    a, b, c, d = x
    return a, -b, -c, -d


def scale(x, a, p):
    return tuple(a*b % p for b in x)


def tau(p):
    # Truncate q times the defining product through q^p.
    c = [0, 1]+[0]*(p-1)
    for j in range(1, p):
        for _ in range(24):
            for k in range(p, j-1, -1):
                c[k] -= c[k-j]
    return c[p]


def lift_graphs(p, graphs):
    # Doubled coordinates in D4*. Divide out simultaneous left Hurwitz
    # units by selecting x only. Group y by its glue class, without quotient.
    def half(m):
        for t in (0, 1):
            yield from vectors(4, 4*m, t)

    def glue(x):
        return x[0] % 2, sum(x) % 4

    units = list(half(1))
    check(len(units) == 24)
    total, balanced, fourth = Counter(), Counter(), Counter()
    for m in range(1, 2*p):
        t = m-p
        ys = defaultdict(list)
        for y in half(2*p-m):
            ys[glue(y)].append(y)
        unseen = set(half(m))
        while unseen:
            x = next(iter(unseen))
            orbit = {tuple(b//2 for b in mul(e, x)) for e in units}
            check(len(orbit) == 24 and orbit <= unseen)
            unseen.difference_update(orbit)
            if t:
                factor = pow(4*m, -1, p)
                for y in ys[glue(x)]:
                    b = scale(mul(bar(x), y), factor, p)
                    check(b in graphs and scale(mul(x, b), 1, p) == scale(y, 1, p))
                    total[b] += 1
                    fourth[b] += t**4
            else:
                # Test every graph directly when x is singular.
                by_residue = Counter(scale(y, 1, p) for y in ys[glue(x)])
                for b in graphs:
                    k = by_residue[scale(mul(x, b), 1, p)]
                    balanced[b] += k
                    total[b] += k
    check(all(total[b] == 10 and balanced[b] == 2*b.count(0) for b in graphs))
    return {b: 63*fourth[b]-54*p**4 for b in graphs}


def main():
    p = 23
    n = p+1
    graphs = {b for b in product(range(p), repeat=4) if (dot(b, b)+1) % p == 0}
    check(len(graphs) == p*(p*p-1))
    S = lift_graphs(p, graphs)
    check(sum(S.values()) == 72*(tau(p)-n*p**4))
    marked = {b for b in graphs if 0 in b}
    counts = Counter(b.count(0) for b in graphs)
    check(counts == {0: 10080, 1: 4*n*(p-3), 2: 6*n})
    print("graphs of determinant -1 by zero count", sorted(counts.items()))

    # Compare every marked graph to the two eigenlines at each of its zeros.
    points = {}
    a8 = 0
    for x in vectors(4, 4*p, 0):
        q = tuple(v//2 for v in x)
        points[line(q, p)] = q
        a8 += 2*sum(v**4 for v in q)-p*p
    check(len(points) == n and a8 == -8*4104)
    d80 = sum(octic(tuple(v//2 for v in x)) for x in vectors(4, 8*p, 0))
    check(d80 == 80*204504)
    axes = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    involutions = {}
    lost, deleted = Counter(), Counter()
    incidences = Counter()
    for b in marked:
        images = {P: line(mul(q, b), p) for P, q in points.items()}
        for P, R in images.items():
            lost[P, R] += S[b]
            deleted[P, R] += 1
        for j, v in enumerate(b):
            if v:
                continue
            e = axes[j]
            r = mul(b, bar(e))
            eigen = {}
            for P, q in points.items():
                z = scale(mul(q, r), 1, p)
                for sign in (-1, 1):
                    if z == scale(q, sign, p):
                        check(sign not in eigen)
                        eigen[sign] = q
                incidences[j, P, images[P]] += 1
            w = mul(eigen[1], bar(eigen[-1]))
            check(S[b] == 126*sum(x**4 for x in w)-54*p**4)
            if j == 0:
                involutions[line(eigen[1], p), line(eigen[-1], p)] = images

    # Reconstruct the losses using the ordered-pair lists of (6).
    check(len(involutions) == p*n)
    kernel = {}
    for P, q in points.items():
        others = {line(mul(q, d), p) for d in axes[1:]}
        check(len(others) == 3 and P not in others)
        for Q, r in points.items():
            w = mul(q, bar(r))
            num = 126*sum(x**4 for x in w)-54*p**4
            factor = 1 if Q in others else 2  # both determinant signs
            kernel[P, Q] = factor*num, factor
    values = Counter()
    whole = 2*sum(S[b] for b in marked)
    for P, q in points.items():
        for R in points:
            weight = size = 0
            for j, e in enumerate(axes):
                check(incidences[j, P, R] == (2*p if line(mul(q, e), p) == R else p-1))
                C = line(mul(points[R], bar(e)), p)
                if P == C:
                    pairs = [(U, V) for U, V in involutions if P in (U, V)]
                else:
                    pairs = [(U, V) for U, V in involutions[P, C].items() if U not in (P, C)]
                for pair in pairs:
                    num, factor = kernel[pair]
                    weight += num
                    size += factor
            check((weight, size) == (2*lost[P, R], 2*deleted[P, R]))
            values[whole-weight] += 1
    check(whole == 14361304320)
    check(5*whole == (360*n*n-4176*n)*p**4+2520*(a8//8)**2-3024*(d80//80))
    check(sum(s*k for s, k in values.items()) == p*n*whole)
    print("p^4 times exceptional total, full and adapted min/max", whole, min(values), max(values))

    # The five-square sum is computed without any graph or E8 lookup.
    raw = 0
    count = 0
    for x in vectors(5, 4*p*p, 0):
        if 0 not in x:
            t = x[0]//2
            raw += 3*(21*t**4-14*t*t*p*p+p**4)
            count += 1
    check(count == 10*(len(graphs)-len(marked)))
    check(raw == sum(v for b, v in S.items() if b not in marked))
    print("five-square points and p^4 times unmarked sum at determinant -1", count, raw)


if __name__ == "__main__":
    main()
