"""Path sign tests in FIVE_FLOW_SIGNS.md. Python 3.12.3, standard library."""

from fractions import Fraction
from itertools import combinations
from math import ceil, comb


def require(condition):
    if not condition:
        raise ValueError("failed sign or flow check")


def boundary(n, edges, values):
    out = [0]*n
    for (u, v), a in zip(edges, values, strict=True):
        out[u] += a
        out[v] -= a
    return out


def route(edges, b):
    """Return (mod-five flow, None) or (None, violating shore)."""
    n = len(b)
    require(set(b) == {-1, 1} and sum(b) == 0)
    arcs = [[] for _ in b]
    for i, (u, v) in enumerate(edges):
        arcs[u].append((v, i, 1))
        arcs[v].append((u, i, -1))
    require(all(len(row) == 3 for row in arcs))
    div = boundary(n, edges, [1]*len(edges))
    need = [(5*a+3*z)//2 for a, z in zip(b, div)]
    x = [0]*len(edges)
    while max(need) > 0:
        queue = [v for v in range(n) if need[v] > 0]
        parent = {v: None for v in queue}
        for v in queue:
            if need[v] < 0:
                break
            for u, i, step in arcs[v]:
                if u not in parent and 0 <= x[i]+step <= 3:
                    parent[u] = (v, i, step)
                    queue.append(u)
        else:
            S = set(queue)
            k = sum((u in S) != (v in S) for u, v in edges)
            require(5*sum(b[u] for u in S) > 3*k)
            return None, S
        need[v] += 1
        while parent[v] is not None:
            v, i, step = parent[v]
            x[i] += step
        need[v] -= 1
    lift = [2*z-3 for z in x]
    require(boundary(n, edges, lift) == [5*a for a in b])
    w = tuple(z % 5 for z in lift)
    require(all(w) and all(t % 5 == 0 for t in boundary(n, edges, w)))
    return w, None


def patterns(m):
    """Bit i reverses alternating path i, starting at i = 0."""
    require(m >= 2)
    return (0, 3, 5) if m % 2 else (0, 1)


def labels(base, paths, mask):
    b = base.copy()
    for j, component in enumerate(paths):
        if (mask >> j) & 1:
            for v in component:
                b[v] *= -1
    return b


def cyclic_six(edges, n):
    # Every cut is specified up to complement by the tree edges it crosses.
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    order = [0]
    parent = {0: None}
    for v in order:
        for u in adj[v]:
            if u not in parent:
                parent[u] = v
                order.append(u)
    require(len(order) == n and all(len(set(row)) == 3 for row in adj))
    sub = [1 << i for i in range(n)]
    for v in order[:0:-1]:
        sub[parent[v]] |= sub[v]
    chords = [(1 << u) | (1 << v) for u, v in edges if parent[u] != v and parent[v] != u]
    checked = 0
    for k in range(1, 6):
        for crossing in combinations(sub[1:], k):
            checked += 1
            S = 0
            for piece in crossing:
                S ^= piece
            c = k
            for mask in chords:
                if (S & mask).bit_count() == 1:
                    c += 1
                    if c >= 6:
                        break
            if c < 6:
                small = S if S.bit_count() <= n//2 else S ^ ((1 << n)-1)
                # Repeatedly remove vertices of degree at most one.
                while small:
                    leaf = next((v for v in range(n) if small >> v & 1 and
                                 sum(small >> u & 1 for u in adj[v]) <= 1), None)
                    require(leaf is not None)
                    small ^= 1 << leaf
    require(checked == sum(comb(n-1, i) for i in range(1, 6)))
    return checked


def example():
    odd = [list(range(s, s+7)) for s in (0, 7, 18, 25)]
    even = [14, 15, 16, 17, 32, 33, 34, 35]
    F = [(u, v) for c in odd+[even] for u, v in zip(c, c[1:]+c[:1])]
    M = [(2, 7), (3, 14), (8, 15), (6, 17), (16, 11), (12, 4), (10, 0),
         (19, 28), (29, 23), (30, 35), (22, 32), (24, 34), (26, 21), (33, 25),
         (1, 18), (5, 20), (9, 27), (13, 31)]
    N = [(c[i], c[(i+1) % len(c)]) for c in odd+[even] for i in range(1, len(c), 2)]
    marks = {c[0] for c in odd}
    require(sorted(v for e in M for v in e) == list(range(36)))
    require(sorted(v for e in N for v in e) == sorted(set(range(36))-marks))
    paths = [[0, 10, 11, 16, 15, 8, 9, 27, 26, 21, 22, 32, 17, 6, 5, 20,
              19, 28, 29, 23, 24, 34, 33, 25], [7, 2, 1, 18]]
    H = [set() for _ in range(36)]
    for u, v in M+N:
        H[u].add(v)
        H[v].add(u)
    for p in paths:
        require(p[0] in marks and p[-1] in marks)
        require(all(v in H[u] for u, v in zip(p, p[1:])))
    require(len({u for p in paths for u in p}) == sum(map(len, paths)))
    plus = {0, 1, 4, 5, 7, 9, 11, 13, 14, 15, 17, 19, 29, 30, 22, 24, 26, 33}
    base = [1 if v in plus else -1 for v in range(36)]
    edges = F+M
    checked = cyclic_six(edges, 36)
    S = set(range(18))
    require(sum(base[:18]) == 4 and len(marks & S) == 2)
    require([sum((u in S) != (v in S) for u, v in a) for a in (M, N, F)] == [4, 2, 2])
    success = []
    words = set()
    for mask in range(4):
        b = labels(base, paths, mask)
        require(all(b[u] == -b[v] for u, v in M+N))
        w, bad = route(edges, b)
        if w is not None:
            words.add(w)
            success.append(mask)
        else:
            require(sum((u in bad) != (v in bad) for u, v in edges) == 6)
    require(success == [1, 2, 3] and len(words) == len(success))
    print("tree subsets", checked, "passing path masks", success)


def edge_bound(alpha, s):
    def linear(z):
        i = z.numerator//z.denominator
        return (1+z-i)*2**i
    return 2*sum(linear(j*alpha) for j in range(s+1))


def moore():
    h = 15
    for target in [18, 23, 30, 36, 40]:
        h = ceil(edge_bound(Fraction(3*(h-11), 3*h-11), 4))
        require(h == target)
    for r, value, target in [(Fraction(23, 16), Fraction(2036, 53), 2),
                             (Fraction(2), 70, 4), (Fraction(4), Fraction(1542, 11), 8)]:
        alpha = 3*(r-1)/(3*r-1)
        require(edge_bound(alpha, 6) == value and value >= 16*target)
        require(edge_bound(alpha, 8)-value > 5*target)


def cube():
    """Enumerate all inclusion-minimal terminal sets on the labelled cube."""
    labels = set(range(16))
    near = {v: {v ^ (1 << i) for i in range(4)} for v in labels}
    even = {v for v in labels if v.bit_count() % 2 == 0}
    six = {v for v in labels if v.bit_count() == 2}
    for m in range(3, 21):
        masks = (0, 3, 5, 6)
        odd = set()
        for j in range(m):
            code = sum(((x >> j) & 1) << i for i, x in enumerate(masks))
            odd ^= {code, code ^ 15}
        require(odd == (six if m % 2 else even))
    counts = []
    for size in (2, 3, 4):
        count = 0
        for terminals in combinations(labels, size):
            leaves = set(terminals)
            if any(not any(v & bit for v in leaves) or all(v & bit for v in leaves)
                   for bit in (1, 2, 4, 8)):
                continue
            if any(not any(all((v ^ u) & bit for u in leaves-{v})
                           for bit in (1, 2, 4, 8)) for v in leaves):
                continue
            count += 1
            if size == 2:
                a, b = terminals
                f = {v: (a ^ v).bit_count() for v in labels}
                tree = {(i, i+1) for i in range(4)}
            else:
                f = {v: v if v in leaves else -1 for v in labels}
                tree = {(-1, v) for v in leaves}
                if size == 3:
                    long = [v for v in leaves if all((v ^ u).bit_count() == 3
                                                     for u in leaves-{v})]
                    require(len(long) == 1)
                    t = long[0]
                    for v in near[t]:
                        f[v] = -2
                    tree.remove((-1, t))
                    tree.update({(-2, t), (-2, -1)})
            require(len(set(f.values())) == 5 and len(tree) == 4)
            for v in leaves:
                require([w for w in labels if f[w] == f[v]] == [v])
                require(sum(f[v] in edge for edge in tree) == 1)
            directions = {v: {f[u] for u in near[v]}-{f[v]} for v in labels}
            require(all(tuple(sorted((f[v], t))) in tree for v in labels for t in directions[v]))
            require(sum(len(d) > 2 for d in directions.values()) <= 1)
            for odd, credit in [(six, True), (even, False)]:
                require(all(not near[v] & odd for v in odd))
                gains = sum(len(directions[v]) <= 2 for v in odd-leaves)
                if credit:
                    gains += len(odd & leaves)
                require(gains >= 5 or any(not directions[v] for v in odd-leaves))
        counts.append(count)
    print("minimal terminal sets by size", counts)


def arithmetic():
    # Finite controls for the cut arithmetic, independent of the written general proof.
    for m in range(2, 21):
        K = 5*m-4
        hits = []
        for t in range(1, m+1):
            for d in range(t, 3*t+1):
                k = 2*d-t
                if k >= K-1 and (k-d) % 2 == 0 and 5*d > 3*k:
                    hits.append((t, d, k))
        require(hits == [(m, 3*m-2, K)])
        for x, y in combinations(patterns(m), 2):
            require((x ^ y).bit_count() % 2 != K % 2)
        if m % 2:
            for x in patterns(m):
                a, b = [v ^ x for v in patterns(m) if v != x]
                require((a & b).bit_count() == 1)
    # Each pair of distinct nonzero even vectors in dimension three has odd overlap.
    even = [x for x in range(8) if x.bit_count() % 2 == 0]
    require(all((x & y).bit_count() == 1 for x, y in combinations(even[1:], 2)))
    print("cut sizes and masks passed")


if __name__ == "__main__":
    arithmetic()
    moore()
    cube()
    example()
