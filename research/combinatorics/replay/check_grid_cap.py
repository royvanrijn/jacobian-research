"""Edel–Bierbrauer cap labels and exact ten-column replacement test."""

from collections import Counter
from itertools import combinations, product
from math import comb

# 0, 1, w, w^2 in F4, w^2 = w + 1. Pack four coordinates low to high.
MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
W = [sum(MUL[2][v >> i & 3] << i for i in range(0, 8, 2)) for v in range(256)]
SL = [(a, b, c, d) for a, b, c, d in product(range(4), repeat=4)
      if MUL[a][d] ^ MUL[b][c] == 1]


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def pack(x, y, u, v):
    return x | (y << 2) | (u << 4) | (v << 6)


def cap():
    points = set()
    for a, b, c, d in SL:
        for e in range(4):
            def first(r, s):
                p = MUL[r][s]
                return MUL[3][MUL[r][e] ^ MUL[s][MUL[e][e]]] ^ MUL[p][p]

            points.add(pack(first(a, b), first(c, d), MUL[a][b], MUL[c][d]))
    return sorted(points)


def columns(points):
    """The actual global coefficients in rows 0, 1, 2."""
    return [(x, W[x], 0) for x in points]


def cycles(cols):
    # Assign the two or three row pairs to distinct columns.
    pairs = [(0, 2), (1, 2), (0, 1)]
    diffs = [[p[i] ^ p[j] for p in cols] for i, j in pairs]
    for row in diffs:
        require(len(set(row)) == len(cols), "zero four-cycle")
    a, b, c = diffs
    for i, j, k in product(range(len(cols)), repeat=3):
        require((a[i] ^ b[j] ^ c[k] == 0) == (i == j == k), (i, j, k))


def permutations(points):
    # Affine F4 maps from the two matrix families in §2. Only their
    # individual actions are needed, without assuming group generation.
    index = {x: i for i, x in enumerate(points)}
    for a, b, c, d in SL:
        for e, j, k in product(range(4), range(2), range(2)):
            def image(t):
                x, y, u, v = (t >> i & 3 for i in range(0, 8, 2))
                x ^= MUL[3][MUL[MUL[e][e]][u] ^ MUL[j][v] ^ e]
                y ^= MUL[3][MUL[k][u] ^ MUL[e][v] ^ MUL[e][e]]

                def pair(r, s):
                    p = MUL[r][s]
                    return (MUL[r][x] ^ MUL[s][y] ^ MUL[p][p],
                            MUL[MUL[r][r]][u] ^ MUL[MUL[s][s]][v] ^ p)

                f, g = pair(a, b)
                h, l = pair(c, d)
                return pack(f, h, g, l)

            values = [image(t) for t in range(256)]
            require(len(set(values)) == 256, "singular affine map")
            # Verify affine F4-linearity on the entire space.
            for t in range(256):
                linear = values[t] ^ values[0]
                require(values[W[t]] ^ values[0] == W[linear], "scalar")
                if t:
                    bit = t & -t
                    require(values[t ^ bit] ^ values[bit] == linear, "additivity")
            yield tuple(index[values[x]] for x in points)


def secants(points):
    # For exterior x, list all pairs with x = w*y + w^2*z.
    edges = {x: [] for x in range(256) if x not in points}
    for i, j in product(range(len(points)), repeat=2):
        if i != j:
            edges[W[points[i]] ^ W[W[points[j]]]].append((i, j))
    for pairs in edges.values():
        require(len({i for pair in pairs for i in pair}) == 2 * len(pairs), pairs)
    return edges


def seeds(edges, perms):
    # Every cover contains one of these choices of one endpoint per pair.
    for size in (5, 9):
        todo = {tuple(sorted(v)) for es in edges.values() if len(es) == size
                for v in product(*es)}
        while todo:
            seed = min(todo)
            yield seed
            for p in perms:
                todo.discard(tuple(sorted(p[i] for i in seed)))


def deletions(edges, starts):
    # Five bits per exterior x. Slot = 15 + number of still unhit pairs.
    initial = test = 0
    touch = [0] * 40
    both = [[0] * 40 for _ in range(40)]
    for x, pairs in edges.items():
        unit = 1 << (5 * x)
        initial += (15 + len(pairs)) * unit
        test |= 16 * unit
        for i, j in pairs:
            touch[i] += unit
            touch[j] += unit
            both[i][j] += unit
            both[j][i] += unit

    def extend(deleted, state, first):
        available = test & ~state
        if 3 * available.bit_count() > len(deleted):
            yield deleted, available
        if len(deleted) < 10:
            for i in range(first, 40):
                if i not in deleted:
                    delta = touch[i] - sum(both[i][j] for j in deleted)
                    yield from extend(deleted + (i,), state - delta, i + 1)

    for seed in starts:
        state = initial - sum(touch[i] for i in seed)
        state += sum(both[i][j] for i, j in combinations(seed, 2))
        yield from extend(seed, state, 0)


def possible(candidates, need, kept):
    """Relaxation using two fresh columns and one retained column at a time."""
    if need == 0:
        return True
    if len({p[0] for p in candidates}) < need:
        return False
    for i, p in enumerate(candidates):
        if len(candidates) - i < need:
            break
        rest = [q for q in candidates[i + 1:]
                if all(p[j] != q[j] and p[j - 1] ^ q[j - 2] not in kept[j]
                       and q[j - 1] ^ p[j - 2] not in kept[j] for j in range(3))]
        if possible(rest, need - 1, kept):
            return True
    return False


def replacements(points):
    edges = secants(points)
    require(Counter(map(len, edges.values())) == {5: 96, 9: 120}, "secants")
    starts = list(seeds(edges, list(permutations(points))))
    require(Counter(map(len, starts)) == {5: 8, 9: 109}, "seed coverage")
    counts = Counter()
    for deleted, available in deletions(edges, starts):
        k = len(deleted)
        counts[k] += 1
        removed = {points[i] for i in deleted}
        labels = removed.copy()
        while available:
            bit = available & -available
            labels.add((bit.bit_length() - 1) // 5)
            available ^= bit
        # Work in scaled coordinates (x, w*y, w^2*z), so their sum is zero.
        fresh = [(x, W[y], x ^ W[y]) for x in labels for y in labels
                 if (x != y or x not in removed) and W[x ^ W[y]] in labels]
        if len(fresh) > k:
            left = set(points) - removed
            kept = [left, {W[x] for x in left}, {W[W[x]] for x in left}]
            require(not possible(fresh, k + 1, kept), deleted)
    visits = sum(comb(40 - len(s), i) for s in starts for i in range(11 - len(s)))
    print(f"{len(starts)} seeds, {visits} visits before filtering, "
          f"{sum(counts.values())} after, by deletion size {dict(sorted(counts.items()))}")


def main():
    points = cap()
    require(len(points) == 40, "width")
    cols = columns(points)
    cycles(cols)
    # A rectangle and a collinear triple fail different cycle tests.
    cycles(columns([0, 1]))
    for bad in (columns([0, 0]), columns([0, 1, 2])):
        try:
            cycles(bad)
        except ValueError:
            continue
        raise AssertionError("invalid grid accepted")
    require(possible([(1, 2, 3), (4, 8, 12)], 2, [{0}] * 3), "positive control")
    print("40 columns, 2340 rectangles and 59280 six-cycles, two bad grids rejected")
    replacements(points)


if __name__ == "__main__":
    main()
