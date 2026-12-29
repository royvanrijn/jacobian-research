"""Generate nonseparating boundary columns for (20) in UNIVERSAL_ELLIPTIC_PERIODS.md.

CPython 3.12.3, standard library. The output is a spanning list in the
strata algebra before restriction. No intersections or ranks are computed.
"""
import argparse
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, permutations, product
import json
from math import factorial


def compositions(total, size):
    if size == 1:
        yield (total,)
    else:
        for i in range(total+1):
            for rest in compositions(total-i, size-1):
                yield (i,) + rest


def partitions(total, limit):
    if total == 0:
        yield ()
    for i in range(min(total, limit), 0, -1):
        for rest in partitions(total-i, i):
            yield (i,) + rest


def degrees(n, edges):
    vals = [0]*n
    for i, j in edges:
        vals[i] += 1
        vals[j] += 1
    return tuple(vals)


def unlabelled(n, edges):
    """Sort vertices by degree, then minimize over ties. Keep all minimizers."""
    deg = degrees(n, edges)
    groups = [tuple(i for i in range(n) if deg[i] == d) for d in sorted(set(deg))]
    best = None
    maps = []
    for order in product(*(permutations(group) for group in groups)):
        seq = sum(order, ())
        p = tuple(seq.index(i) for i in range(n))
        code = tuple(sorted((min(p[i], p[j]), max(p[i], p[j])) for i, j in edges))
        if best is None or code < best:
            best, maps = code, []
        if code == best:
            maps.append(p)
    # Each minimizer maps the input to best. Compose with the inverse of
    # one minimizer to get the vertex permutations preserving best.
    inv = [maps[0].index(i) for i in range(n)]
    return best, tuple(tuple(p[j] for j in inv) for p in maps)


@cache
def graphs(n, e):
    """Connected looped multigraphs by deleting a leaf or a cycle edge."""
    if n == 1:
        return {((0, 0),)*e: ((0,),)}
    if e < n-1:
        return {}
    if e == n-1:
        old = graphs(n-1, e-1)
        choices = [(i, n-1) for i in range(n-1)]
    else:
        old = graphs(n, e-1)
        choices = list(combinations_with_replacement(range(n), 2))
    ans = {}
    for graph in old:
        for edge in choices:
            key, group = unlabelled(n, graph+(edge,))
            ans[key] = group
    return ans


@cache
def local(genus, marks, degree, budget):
    # Kap indices, ordinary leg powers (unordered), incident flag powers.
    result = []
    for d in range(min(budget, max(0, genus-1))+1):
        for k in range(d+1):
            for kap in partitions(k, k):
                for psi in compositions(d-k, marks+degree):
                    legs = psi[:marks]
                    if legs == tuple(sorted(legs)):
                        result.append((d, kap, legs, psi[marks:]))
    return result


def decorate(genera, legs, deg, budget):
    if not genera:
        if budget == 0:
            yield ()
        return
    for d, kap, marks, powers in local(genera[0], legs[0], deg[0], budget):
        for rest in decorate(genera[1:], legs[1:], deg[1:], budget-d):
            yield ((genera[0], kap, marks, powers),) + rest


def canonical(data, edges, group):
    flags = [iter(v[-1]) for v in data]
    powers = [(i, next(flags[i]), j, next(flags[j])) for i, j in edges]

    def encode(p):
        vertices = [None]*len(p)
        for i, v in enumerate(data):
            vertices[p[i]] = v[:3]
        pairs = []
        for i, a, j, b in powers:
            left, right = sorted(((p[i], a), (p[j], b)))
            pairs.append(left+right)
        return tuple(vertices), tuple(sorted(pairs))

    return min(map(encode, group))


def columns(g=7):
    """Two interchangeable legs, genus and total codimension both g."""
    for e in range(1, g+1):
        for n in range(1, e+1):  # b1 = e-n+1 >= 1
            r = e-n+1
            for edges, group in sorted(graphs(n, e).items()):
                deg = degrees(n, edges)
                seen = set()
                for legs in compositions(2, n):
                    minimum = tuple(int(d+l < 3) for d, l in zip(deg, legs))
                    remaining = g-r-sum(minimum)
                    if remaining < 0:
                        continue
                    for free in compositions(remaining, n):
                        genera = tuple(a+b for a, b in zip(minimum, free))
                        if 0 not in genera:
                            continue
                        for data in decorate(genera, legs, deg, g-e):
                            key = canonical(data, edges, group)
                            if key not in seen:
                                seen.add(key)
                                yield r, key


def verify(g, r, key):
    vertices, pairs = key
    assert r == 1+len(pairs)-len(vertices) >= 1
    assert r+sum(v[0] for v in vertices) == g
    assert sum(len(v[2]) for v in vertices) == 2
    degree = [sum(k)+sum(legs) for _, k, legs in vertices]
    valence = [len(v[2]) for v in vertices]
    for i, a, j, b in pairs:
        degree[i] += a
        degree[j] += b
        valence[i] += 1
        valence[j] += 1
    assert sum(degree)+len(pairs) == g
    for (h, _, _), d, v in zip(vertices, degree, valence):
        assert 2*h-2+v > 0 and d <= max(0, h-1)


def small_graphs():
    """Compare construction with all multisets of at most four edges."""
    for e in range(1, 5):
        for n in range(1, e+1):
            pairs = list(combinations_with_replacement(range(n), 2))
            counts = Counter()
            for edges in combinations_with_replacement(pairs, e):
                reached = {0}
                for _ in range(n-1):
                    for i, j in edges:
                        if i in reached or j in reached:
                            reached.update((i, j))
                if len(reached) < n:
                    continue
                def encode(p):
                    return tuple(sorted(tuple(sorted((p[i], p[j]))) for i, j in edges))
                counts[min(map(encode, permutations(range(n))))] += 1
            computed = graphs(n, e)
            assert len(counts) == len(computed)
            for edges, group in computed.items():
                key = min(tuple(sorted(tuple(sorted((p[i], p[j]))) for i, j in edges))
                          for p in permutations(range(n)))
                assert counts.pop(key) * len(group) == factorial(n)
            assert not counts

    # Loop reversal, interchange of parallel edges and the two vertex orders.
    graph, group = unlabelled(2, ((0, 0), (0, 1), (0, 1), (1, 1)))
    def labelled(a, b):
        return canonical(((4, (), (), a), (4, (), (), b)), graph, group)
    sample = labelled((1, 0, 1, 0), (1, 0, 0, 0))
    assert sample == labelled((0, 1, 0, 1), (0, 1, 0, 0))
    assert sample == labelled((0, 0, 1, 0), (1, 0, 1, 0))
    assert sample != labelled((1, 0, 1, 0), (0, 1, 0, 0))


def run(emit):
    if not __debug__:
        raise RuntimeError("run without -O")
    assert len(graphs(7, 6)) == 11  # unlabelled trees
    assert len(graphs(2, 2)) == 2   # double edge or one loop and one bridge
    small_graphs()
    counts = Counter()
    for r, key in columns():
        verify(7, r, key)
        counts[r] += 1
        if emit:
            print(json.dumps(key, separators=(",", ":")))
    assert sorted(counts.items()) == list(enumerate(
        (207241, 289524, 154724, 32915, 2724, 81, 1), start=1))
    if not emit:
        print("cycle rank:", sorted(counts.items()))
        print("total:", sum(counts.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true", help="write one JSON column per line")
    run(parser.parse_args().emit)
