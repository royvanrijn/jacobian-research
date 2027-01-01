"""Finite controls for FIVE_FLOW.md. Use SageMath 10.9 for --symbols."""
import sys
from itertools import combinations, product


def symbols():
    from sage.all import EllipticCurve, GF, QQ, ZZ

    curve = EllipticCurve([1, -1, 1, -1, -14])
    plus = curve.modular_symbol(+1, implementation="sage")
    assert curve.conductor() == 17 and plus(0) == QQ(1)/4
    weights = {}
    for p, g in [(251, 6), (421, 2), (431, 7), (1061, 2)]:
        assert ZZ(p).is_prime() and p % 5 == 1
        orders = curve.change_ring(GF(p)).abelian_group().invariants()
        assert sum(d % 5 == 0 for d in orders) == 1
        assert GF(p)(g).multiplicative_order() == p - 1
        w = [0]*p
        for i in range(p - 1):
            w[pow(g, i, p)] = i % 5
        weights[p] = w
    pairs = []
    for p, q in combinations(weights, 2):
        a, b = weights[p], weights[q]
        n = p*q
        # A nonunit has weight zero. Sum directly in the rationals.
        total = sum(a[t % p]*b[t % q]*plus(QQ(t)/n) for t in range(1, n)
                    if a[t % p] and b[t % q])
        pairs.append(int(GF(5)(total)))
    assert pairs == [0, 1, 2, 2, 1, 3]
    ab, ac, ar, bc, br, _ = pairs
    assert ab == 0 and ac*ar*bc*br % 5 and (bc*ar - ac*br) % 5
    print("17a1 pair residues", pairs)


def layout(n, edges):
    """Orient tree edges down and chords up. Return the chord sets and links."""
    adj = [[] for _ in range(n)]
    for i, (x, y) in enumerate(edges):
        adj[x].append((y, i))
        adj[y].append((x, i))
    depth, parent, tree = {}, {}, []
    oriented = [None]*len(edges)

    def visit(x, height):
        depth[x] = height
        for y, i in adj[x]:
            if oriented[i] is not None:
                continue
            oriented[i] = x, y
            if y not in depth:
                parent[y] = x, i
                visit(y, height + 1)
                tree.append(i)

    for x in range(n):
        if x not in depth:
            visit(x, 0)
    chords = sorted(set(range(len(edges))) - set(tree))
    assert len(chords) == len(edges) - len(parent)
    rows = [set() for _ in edges]
    top = {}
    for i in chords:
        x, y = oriented[i]
        rows[i].add(i)
        top[i] = depth[y], i
        while x != y:
            x, j = parent[x]
            rows[j].add(i)
    links = []
    for j in tree:  # postorder
        group = rows[j]
        if not group:
            assert components(n, edges[:j] + edges[j+1:]) > components(n, edges)
            continue
        heads = group - {b for a, b in links if a in group and b in group}
        first = min(heads, key=top.get)
        links.extend((first, b) for b in sorted(heads - {first}))
    assert len(links) <= max(0, len(chords) - 1)
    for group in filter(bool, rows):
        # The cofactor of the incidence block after deleting the mark is a unit.
        inside = [(a, b) for a, b in links if a in group and b in group]
        assert len(inside) == len(group) - 1
        assert components(n=0, edges=inside, vertices=group) == 1
    return chords, rows, links, oriented


def components(n, edges, vertices=None):
    parts = {v: v for v in (range(n) if vertices is None else vertices)}
    for u, v in edges:
        a, b = parts[u], parts[v]
        if a != b:
            for x in parts:
                if parts[x] == b:
                    parts[x] = a
    return len(set(parts.values()))


def counts(n, edges):
    chords, rows, links, oriented = layout(n, edges)
    values = []
    for q in (4, 5):
        total = 0
        for assignment in product(range(1, q), repeat=len(chords)):
            x = dict(zip(chords, assignment))
            balance = [0]*n
            full = True
            for (a, b), row in zip(oriented, rows):
                if q == 4:
                    z = 0
                    for i in row:
                        z ^= x[i]
                    balance[a] ^= z
                    balance[b] ^= z
                else:
                    z = sum(x[i] for i in row) % 5
                    balance[a] += z
                    balance[b] -= z
                full &= z != 0
            assert all(v % q == 0 for v in balance)
            total += full
        values.append(total)
    # Independent inclusion-exclusion on all edge subsets.
    poly = [0]*(len(chords) + 1)
    for r in range(len(edges)+1):
        for kept in combinations(edges, r):
            poly[r - n + components(n, kept)] += (-1)**(len(edges) - r)
    assert values == [sum(a*q**i for i, a in enumerate(poly)) for q in (4, 5)]
    print("beta, fixed primes, F(4), F(5)", len(chords), len(chords)+len(links), *values)
    return values


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--symbols"]):
        raise SystemExit("Use Python without -O and optionally --symbols under SageMath.")
    for mask in range(1 << 10):
        edges = [e for i, e in enumerate(combinations(range(5), 2)) if mask >> i & 1]
        chords, rows, _, oriented = layout(5, edges)
        for chord in chords:
            balance = [0]*5
            for (u, v), row in zip(oriented, rows):
                if chord in row:
                    balance[u] += 1
                    balance[v] -= 1
            assert not any(balance)
    print("All 1024 labelled simple graphs on five vertices passed")
    assert counts(0, []) == [1, 1]
    assert counts(4, [(0, 0), (1, 2)]*2) == [27, 64]
    assert counts(3, [(0, 0), (1, 2)]) == [0, 0]
    assert counts(2, [(0, 1)]*3) == [6, 12]
    petersen = ([(i, (i+1) % 5) for i in range(5)] + [(i, i+5) for i in range(5)]
                + [(i+5, 5+(i+2) % 5) for i in range(5)])
    assert counts(10, petersen) == [0, 240]
    if sys.argv[1:]:
        symbols()


if __name__ == "__main__":
    main()
