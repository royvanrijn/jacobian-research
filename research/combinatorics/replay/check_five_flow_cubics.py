"""Normal forms for FIVE_FLOW_CUBICS.md. Pure Python, coefficients in F_5."""

from itertools import combinations, product
from math import prod


def require(test):
    if not test:
        raise ValueError("failed cubic reduction check")


def add(dst, key, a):
    z = (dst.get(key, 0) + a) % 5
    if z:
        dst[key] = z
    else:
        dst.pop(key, None)


def times(f, g):
    ans = {}
    for a, x in f.items():
        for b, y in g.items():
            add(ans, tuple(i+j for i, j in zip(a, b)), x*y)
    return ans


def setup(edges, root=0):
    """Eliminate vertex equations and then chosen coordinates by row operations."""
    n = len(edges)//3
    inc = [{} for _ in range(2*n)]
    for e, (v, w) in enumerate(edges):
        require(v != w and 0 <= v < 2*n and 0 <= w < 2*n)
        inc[v][e] = 1
        inc[w][e] = -1
    require(all(len(row) == 3 for row in inc))
    # Edge indices are nonnegative. Store t, x1, ... at keys -1, -2, ...
    forms = [{i: 1} for i in range(len(edges))]
    rows = [r.copy() for r in inc]

    def eliminate(row):
        col = next(i for i in row if i >= 0)
        inv = pow(row[col], -1, 5)
        for f in rows + forms:
            if col in f:
                c = -f[col]*inv
                for i, a in row.items():
                    add(f, i, c*a)

    while rows:
        eq = rows.pop()
        if eq:
            eliminate(eq)
    require(all(forms) and len({i for f in forms for i in f}) == n+1)
    eliminate({**forms[root], -1: -1})
    used = {root}
    pivots = []
    oriented = [(root, 1)]
    for j in range(1, n+1):
        known = {e for e, f in enumerate(forms) if max(f) < 0}
        candidates = []
        for v, row in enumerate(inc):
            inside = set(row) & known
            if len(inside) == 1:
                y, = inside
                a, b = sorted(set(row) - known)
                candidates.append((y in used, v, y, a, b))
        _, v, y, a, b = min(candidates)
        pivots.append((y, inc[v][y]))
        oriented.extend([(a, inc[v][a]), (b, -inc[v][b])])
        eliminate({**forms[a], -1-j: -inc[v][a]})
        used.update((a, b))
    require(len(used) == 2*n+1 and all(max(f) < 0 for f in forms))
    unit = [tuple(int(i == j) for j in range(n+1)) for i in range(n+1)]

    def linear(e, sign=1):
        return {unit[-1-i]: sign*c % 5 for i, c in forms[e].items()}

    for row in inc:
        check = {}
        for e, sign in row.items():
            for a, z in linear(e, sign).items():
                add(check, a, z)
        require(not check)
    parents = [linear(*p) for p in pivots]
    for j, parent in enumerate(parents, 1):
        require(all(not any(a[j:]) for a in parent))
        require(linear(*oriented[2*j-1]) == {unit[j]: 1})
        expected = parent.copy()
        add(expected, unit[j], 1)
        require(expected == linear(*oriented[2*j]))
    return (unit, parents, [linear(e) for e in range(len(edges))],
            sorted(set(range(len(edges))) - used), prod(s for _, s in oriented))


def reducer(unit, parents):
    rules = []
    for j, y in enumerate(parents, 1):
        x = {unit[j]: 1}
        # x^3 = y x^2 - y^2 x + y^3
        rhs = times(y, times(x, x))
        yy = times(y, y)
        for a, z in times(yy, x).items():
            add(rhs, a, -z)
        for a, z in times(yy, y).items():
            add(rhs, a, z)
        rules.append((j, rhs))

    def normal(f):
        for j, rhs in reversed(rules):
            pending = f.copy()
            f = {}
            while pending:
                a, z = pending.popitem()
                if a[j] < 3:
                    add(f, a, z)
                else:
                    b = list(a)
                    b[j] -= 3
                    for c, v in rhs.items():
                        add(pending, tuple(x+y for x, y in zip(b, c)), z*v)
        return f

    return normal


def dehom(f):
    ans = {}
    for a, z in f.items():
        add(ans, (0,) + a[1:], z)
    return ans


def rank(vectors):
    basis = {}
    for v in vectors:
        v = v.copy()
        while v:
            a = max(v)
            if a not in basis:
                basis[a] = v
                break
            c = -v[a]*pow(basis[a][a], -1, 5)
            for b, z in basis[a].items():
                add(v, b, c*z)
    return len(basis)


def evaluate(linear, point):
    return sum(c*point[a.index(1)] for a, c in linear.items()) % 5


def function_remainder(f):
    ans = {}
    for a, z in f.items():
        add(ans, tuple((v-1) % 4 + 1 if v else 0 for v in a), z)
    return ans


def compare_orders(forms, unit, parents, q, normal, words):
    n = len(parents)
    edge_product = {(0,)*(n+1): 1}
    for l in forms:
        edge_product = function_remainder(times(edge_product, l))
    # Include the cubic of the first vertex, which vanishes on all full words.
    x, y = {unit[1]: 1}, parents[0]
    diff = x.copy()
    for a, z in y.items():
        add(diff, a, -z)
    squares = times(x, x)
    for a, z in times(y, y).items():
        add(squares, a, z)
    tests = [{(0,)*(n+1): 1}] + [{u: 1} for u in unit]
    tests += [times(forms[0], forms[1]), times(diff, squares)]
    for test in tests:
        j = sum(next(iter(test)))
        actual = function_remainder(times(edge_product, test))
        rem = normal(times(q, test))
        hits = 0
        for p, _ in words:
            value = sum(z*prod(v**i for v, i in zip(p, a)) for a, z in test.items())
            hits += int(value % 5 != 0)
        require(bool(rem) == bool(actual) == bool(hits))
        if hits:
            s = min(a[0] for a in rem)
            require(max(map(sum, actual)) == 3*n+j-4*(s//4))
            d = n+1-j+s
            require(hits >= 3**(d//2)*(1+d % 2))


def check(edges, root=0):
    unit, parents, forms, rest, sign = setup(edges, root)
    n = len(parents)
    normal = reducer(unit, parents)
    q = {(0,)*(n+1): 1}
    for e in rest:
        q = normal(times(q, forms[e]))
    # Direct point tests are used as controls, never to infer zeros in a nonreduced ring.
    words = []
    singular = 0
    for tail in product(range(5), repeat=n):
        p = (1,) + tail
        y = [evaluate(f, p) for f in parents]
        ok = all((x-b)*(x*x+b*b) % 5 == 0 for x, b in zip(tail, y))
        singular += int(ok and 0 in y)
        w = tuple(evaluate(f, p) for f in forms)
        if all(w):
            require(ok)
            words.append((p, w))
    compare_orders(forms, unit, parents, q, normal, words)
    cols = []
    for tail in product(range(3), repeat=n):
        a = (0,) + tail
        rem = dehom(normal(times(q, {a: 1})))
        cols.append(rem)
        weight = sum(prod(w)*prod(x**j for x, j in zip(p, a)) for p, w in words)
        require(rem.get((0,)+(2,)*n, 0) == sign*(-1)**n*weight % 5)
    require(rank(cols) == len(words))
    forms_to_test = [dehom(normal(times(q, {u: 1}))) for u in unit]
    require(rank(forms_to_test) == rank(dict(enumerate(p)) for p, _ in words))
    order = min(a[0] for a in q) if q else None
    return len(words), singular, order, rank(forms_to_test)


def main():
    prism = [(a+i, a+(i+1) % 3) for a in (0, 3) for i in range(3)]
    prism += [(i, i+3) for i in range(3)]
    petersen = [(i, i+5) for i in range(5)]
    petersen += [(a+i, a+(i+s) % 5) for a, s in [(0, 1), (5, 2)] for i in range(5)]
    ring = [(2*i, 2*i+1) for i in range(5) for _ in range(2)]
    ring += [(2*i+1, (2*i+2) % 10) for i in range(5)]
    for name, edges, root, expected in [
            ("K4", list(combinations(range(4), 2)), 0, (6, 0, 0, 3)),
            ("K33", list(product(range(3), range(3, 6))), 0, (15, 0, 0, 4)),
            ("prism", prism, 0, (12, 3, 0, 4)),
            ("Petersen", petersen, 0, (60, 21, 0, 6)),
            ("five digons", ring, 10, (243, 0, 4, 6))]:
        got = check(edges, root)
        require(got == expected)
        print(name, got)
    # A cubic graph with a bridge is outside the hypotheses.
    bridge = [(0, 1), (0, 1), (1, 2), (0, 2), (2, 3), (3, 4), (3, 5), (4, 5), (4, 5)]
    try:
        setup(bridge)
    except ValueError:
        pass
    else:
        raise ValueError("accepted a bridge")


if __name__ == "__main__":
    main()
