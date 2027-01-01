"""Finite controls for FIVE_FLOW_FOUR_PAIRS.md, Python 3.12.3, standard library."""

from itertools import combinations
from math import comb

from check_five_flow_signs import route


def require(ok):
    if not ok:
        raise ValueError("failed four-pair control")


def pack(edges, n, copies, limit):
    """Produce trees by exchanging edges. Only the checked outputs are used."""
    trees = [set() for _ in range(copies)]
    for _ in range(copies*(n-1)):
        prior = {e: None for e in range(len(edges)) if sum(e in t for t in trees) < limit}
        order = list(prior)
        adj = [[] for _ in trees]
        for j, t in enumerate(trees):
            adj[j] = [[] for _ in range(n)]
            for e in sorted(t):
                x, y = edges[e]
                adj[j][x].append((y, e))
                adj[j][y].append((x, e))
        for e in order:
            x, y = edges[e]
            for j, t in enumerate(trees):
                if e in t:
                    continue
                q = [x]
                paths = {x: []}
                for u in q:
                    for v, f in adj[j][u]:
                        if v not in paths:
                            paths[v] = paths[u]+[f]
                            q.append(v)
                if y not in paths:
                    t.add(e)
                    while prior[e] is not None:
                        k, f = prior[e]
                        trees[k].remove(e)
                        trees[k].add(f)
                        e = f
                    break
                for f in paths[y]:
                    if f not in prior:
                        prior[f] = (j, e)
                        order.append(f)
            else:
                continue
            break
        else:
            raise ValueError("no packed trees found")
    require(all(sum(e in t for t in trees) <= limit for e in range(len(edges))))
    return trees


def cuts(edges, groups, maximum, copies, limit):
    # A cut of size k meets one tree at most floor(k*limit/copies) times.
    n = len(groups)
    index = {x: i for i, g in enumerate(groups) for x in g}
    g = [(index[x], index[y]) for x, y in edges if index[x] != index[y]]
    trees = pack(g, n, copies, limit)
    for tree in trees:
        adj = [[] for _ in groups]
        masks = [0]*n
        whole = [sum(1 << x for x in group) for group in groups]
        for e, (x, y) in enumerate(g):
            if e in tree:
                adj[x].append(y)
                adj[y].append(x)
            else:
                masks[x] ^= 1 << e
                masks[y] ^= 1 << e
        order = [0]
        parent = {0: None}
        for v in order:
            for u in adj[v]:
                if u not in parent:
                    parent[u] = v
                    order.append(u)
        require(len(tree) == n-1 and len(order) == n)
        for v in order[:0:-1]:
            masks[parent[v]] ^= masks[v]
            whole[parent[v]] ^= whole[v]
        require(masks[0] == 0)
        for k in range(1, maximum*limit//copies+1):
            count = 0
            for subset in combinations(range(1, n), k):
                count += 1
                bits = 0
                for v in subset:
                    bits ^= masks[v]
                size = k+bits.bit_count()
                if size <= maximum:
                    side = 0
                    for v in subset:
                        side ^= whole[v]
                    require(sum(((side >> x) ^ (side >> y)) & 1 for x, y in edges) == size)
                    yield size, side
            require(count == comb(n-1, k))


def cyclic(adj, shore):
    while shore:
        for i, row in enumerate(adj):
            if (shore >> i) & 1 and (row & shore).bit_count() < 2:
                shore ^= 1 << i
                break
        else:
            return True
    return False


def check(name, contacts, plus, marks, bound):
    z, num = (9, 5) if name == "star" else (7, 6)
    size = z*num
    n = size+len(contacts)
    leaves = [list(range(i, i+z)) for i in range(0, size, z)]
    center = list(range(size, n))
    cycles = leaves + [center]
    M = [(x, y) for x, y in enumerate(contacts, size)]
    if name == "triangle":
        M.extend([(0, 7), (9, 14), (16, 2)])
    require(sorted(v for e in M for v in e) == list(range(n)))
    F = [(x, y) for c in cycles for x, y in zip(c, c[1:]+c[:1])]
    edges = F+M
    adj = [0]*n
    for x, y in edges:
        adj[x] |= 1 << y
        adj[y] |= 1 << x
    require(all(row.bit_count() == 3 for row in adj))
    full = (1 << n)-1
    for k, s in cuts(edges, [[i] for i in range(n)], bound-1, 3, 2):
        require(k >= 2 and not (cyclic(adj, s) and cyclic(adj, full ^ s)))
    if name in ("star", "even"):
        for i in range(0, len(contacts), num):
            require({x//z for x in contacts[i:i+num]} == set(range(num)))
    require(len(marks) == 6)
    groups = []
    N = []
    for c in cycles:
        if len(c) % 2:
            i, = (i for i, x in enumerate(c) if x in marks)
            c = c[i:]+c[:i]
            groups.append([c[-1], c[0], c[1]])
            groups.extend([c[i], c[i+1]] for i in range(2, len(c)-1, 2))
        else:
            groups.extend([c[i], c[i+1]] for i in range(0, len(c), 2))
        N.extend((c[i], c[(i+1) % len(c)]) for i in range(1, len(c), 2))
    require(sorted(x for g in groups for x in g) == list(range(n)))
    H = [[] for _ in range(n)]
    for a, b in M+N:
        H[a].append(b)
        H[b].append(a)
    signs = [0]*n
    components = []
    for x in marks+list(range(n)):
        if signs[x]:
            continue
        signs[x] = 1
        q = [x]
        for v in q:
            for u in H[v]:
                if not signs[u]:
                    signs[u] = -signs[v]
                    q.append(u)
                require(signs[u] == -signs[v])
        components.append(q)
    on_cycles = set(sum(components[3:], []))
    if name != "star":
        p = components[2 if name == "triangle" else 1]
        require(all(u in on_cycles for x in [p[0], p[-1]] for u in range(n)
                    if (x, u) in F or (u, x) in F))
    if name == "triangle":
        require(components[0] == [0, 7])
    require(all(c[0] in marks and c[-1] in marks for c in components[:3]))
    J = set()
    for k, s in cuts(edges, groups, 10, 2, 1):
        inside = [x for x in marks if (s >> x) & 1]
        if len(inside) == 4:
            inside = [x for x in marks if x not in inside]
            s ^= full
        if len(inside) != 2 or any(set(inside) == {c[0], c[-1]} for c in components[:3]):
            continue
        if cyclic(adj, s) and cyclic(adj, full ^ s):
            J.add((tuple(inside), k, sum(((s >> x) ^ (s >> y)) & 1 for x, y in M)))
    require(len({p for p, k, m in J}) == {"triangle": 1, "star": 1}.get(name, 0))
    if name == "triangle":
        require(J == {((7, 14), 10, 8)})
    print(name, "cyclic pairs and counts (pair, cut, matching)", sorted(J))
    if plus:
        signs = [1 if i in plus else -1 for i in range(n)]
        require(all(signs[x] == -signs[y] for x, y in M+N))
        s = set(range(21)) | set(range(42, 52)) | set(range(62, 72))
        require(sum(signs[i] for i in s) == 7)
        require(sum((x in s) != (y in s) for x, y in edges) == 11)
    passing = []
    for mask in range(8):
        b = signs.copy()
        for i in range(3):
            if mask & (1 << i):
                for v in components[i]:
                    b[v] *= -1
        word, shore = route(edges, b)
        if word:
            require(shore is None)
            passing.append(mask)
    print("passing", passing)
    require(passing == list(range(1 if name == "empty" else 0, 8)))


if __name__ == "__main__":
    check("empty",
          [13, 2, 18, 24, 8, 1, 32, 16, 10, 6, 40, 31, 37, 28, 5, 21, 36, 30, 39, 25, 9,
           3, 20, 22, 12, 0, 17, 4, 7, 15, 11, 19, 41, 29, 23, 33, 26, 35, 14, 34, 27,
           38],
          [0, 1, 3, 5, 7, 8, 11, 12, 14, 16, 18, 19, 23, 25, 27, 30, 31, 33, 36, 38, 40,
           42, 43, 45, 48, 50, 51, 54, 55, 57, 60, 62, 64, 65, 68, 69, 71, 74, 75, 78, 79,
           81],
          [0, 7, 14, 21, 28, 35],
          7)
    check("triangle",
          [31, 6, 38, 13, 23, 32, 3, 35, 15, 21, 37, 25, 29, 12, 27, 34, 18, 11, 5, 39,
           20, 33, 17, 24, 41, 19, 8, 4, 30, 1, 10, 40, 26, 28, 36, 22],
          [],
          [0, 7, 14, 21, 28, 35],
          7)
    check("star",
          [18, 32, 1, 17, 43, 6, 15, 36, 34, 20, 16, 38, 28, 23, 5, 10, 37, 0, 35, 26, 7,
           41, 13, 22, 30, 2, 44, 14, 24, 27, 11, 19, 3, 33, 40, 12, 31, 21, 8, 39, 25,
           29, 9, 42, 4],
          [],
          [0, 9, 18, 27, 36, 45],
          7)
    check("even",
          [27, 10, 4, 31, 41, 14, 22, 30, 0, 18, 8, 38, 2, 35, 7, 16, 26, 34, 39, 15, 12,
           29, 23, 1, 20, 28, 6, 9, 40, 24, 32, 21, 5, 13, 19, 37, 33, 3, 25, 11, 17, 36],
          [],
          [0, 7, 14, 21, 28, 35],
          7)
