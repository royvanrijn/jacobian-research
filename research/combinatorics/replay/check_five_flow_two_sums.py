"""Exact finite checks for FIVE_FLOW_TWO_SUMS.md, using the standard library."""
from collections import Counter
from itertools import permutations, product


def five_cycles():
    # 30*M is 6 times the identity plus the sum of all 24 cycle actions.
    cycles = []
    for tail in permutations(range(1, 5)):
        order = (0,) + tail
        perm = [0] * 5
        for a, b in zip(order, order[1:] + (0,)):
            perm[a] = b
        cycles.append(perm)
    assert len(set(map(tuple, cycles))) == 24
    # (e_i-e_4)(e_j-e_4)^t form a basis, with trace 1+[i=j].
    # Subtract the trace times the (0,1) element to obtain a trace-zero basis.
    pairs = list(product(range(5), repeat=2))
    basis = 0
    for i, j in product(range(4), repeat=2):
        if (i, j) == (0, 1):
            continue
        x = Counter()
        for a, b, weight in ((i, j, 1), (0, 1, -1 - (i == j))):
            x[a, b] += weight
            x[4, 4] += weight
            x[a, 4] -= weight
            x[4, b] -= weight
        assert sum(x[a, a] for a in range(5)) == 0
        for a, b in pairs:
            exact = 6 * x[a, b] + sum(x[p[a], p[b]] for p in cycles)
            formula = (6 * x[a, b] + 2 * (x[a, a] + x[b, b] + x[a, b] - x[b, a])
                       if a != b else 0)
            assert exact == formula
        basis += 1
    assert basis == 15
    print("five-cycle average on", basis, "basis elements")


def tables():
    # Include a nonnegative table of form (2) and the all-words table.
    # Adding signed combinations of partition columns tests the norm identity
    # independently of positivity.
    for n in range(5, 9):
        words = [x for x in product(range(1, 5), repeat=n) if sum(x) % 5 == 0]
        axes = [((a + b) % 5 == 0, (c + d) % 5 == 0)
                for a, b, c, d, *_ in words]
        assert all((u, v) in axes for u, v in ((0, 1), (1, 0)))
        assert ((1, 1) in axes) == (n > 5)
        for test in range(4):
            t = Counter()
            for w, (u, v) in zip(words, axes):
                a, b, c, d, e = w[:5]
                cross = int((a + c) % 5 == 0 and (n == 5 or (b + d) % 5 == 0))
                t[w] = (2 * u + 3 * v, 1, cross,
                        3 * cross - 2 * ((a + c + e) % 5 == 0) + u - v)[test]
            # Apply 4(I-E) successively to avoid division.
            h = t
            for i in [0, 2]:
                nxt = Counter()
                for w in words:
                    nxt[w] = 4 * h[w]
                    if (w[i] + w[i + 1]) % 5 == 0:
                        nxt[w] -= sum(h[w[:i] + (a, 5-a) + w[i+2:]]
                                      for a in range(1, 5))
                h = nxt
            squared = sum(value * value for value in h.values())
            mixed = 256 * sum(t[w] ** 2 for w, (u, v) in zip(words, axes)
                              if not u and not v)
            assert mixed <= squared <= 3 * mixed
            assert (squared == 0) == (test == 0)
    print("16 boundary tables, degrees 5 through 8")


def grid():
    def covered(x, y):
        return x % 5 == 0 or y % 5 == 0

    for x, y in product(range(5), repeat=2):
        for d in (-1, 1):
            triangle = [(x, y), (x+d, y), (x, y+d)]
            assert all(covered(*p) for p in triangle) == (x == y == 0)
            for i, j in ((0, 1), (0, 2), (1, 2)):
                # Across edge ij the other triangle has the reflected third point.
                k = 3 - i - j
                other = tuple(triangle[i][a] + triangle[j][a] - triangle[k][a]
                              for a in range(2))
                assert not all(covered(*p) for p in triangle + [other])
        assert not all(covered(x+i, y-i) for i in range(3))
    print("grid triangles, adjacent pairs and diagonal triples modulo 5")


def example():
    roots = {
        "p": [(1, 4), (7, (9, 10))],
        "q": [(2, 5), (8, (11, 13))],
        "s": [0, 3, 6, 12],
        "central": [((0, (1, 2)), (3, (4, 5))),
                    ((6, (7, 8)), (9, (10, 11))), (12, 13)]
    }
    endpoints = [[] for _ in range(14)]
    groups = []
    internal = []

    def walk(branch, parent):
        if isinstance(branch, int):
            endpoints[branch].append(parent)
            return [branch]
        v = len(internal)
        internal.append((parent, v))
        leaves = walk(branch[0], v) + walk(branch[1], v)
        groups.append(leaves)
        return leaves

    by_root = {root: sum((walk(b, root) for b in branches), [])
               for root, branches in roots.items()}
    assert all(len(e) == 2 for e in endpoints)
    edges = [frozenset("o" if v in ("p", "q", "s") else v for v in e)
             for e in internal + endpoints]
    assert all(len(e) == 2 for e in edges) and len(set(edges)) == len(edges)
    degrees = Counter(v for e in edges for v in e)
    assert degrees.pop("o") == 8 and set(degrees.values()) == {3}
    real = [-11 if i in (0, 6, 12) else 3 for i in range(14)]
    mod = [4 if i in (7, 8) else 1 for i in range(14)]
    assert sum(real) == 0 and sum(mod) % 5 == 0
    for group in groups:
        assert 3 <= abs(sum(real[i] for i in group)) <= 11
        assert sum(mod[i] for i in group) % 5
    for root, bound in zip(("p", "q", "s"), (5, 5, -11)):
        assert sum(1 if real[i] > 0 else -4 for i in by_root[root]) == bound
        assert sum(real[i] for i in by_root[root]) * 5 == 14 * bound + len(by_root[root])
    assert [sum(mod[i] for i in by_root[r]) % 5 for r in ("p", "q")] == [3, 3]
    print("14/3 example, simple graph on", len(degrees) + 1, "vertices, P=Q=3")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    five_cycles()
    tables()
    grid()
    example()
