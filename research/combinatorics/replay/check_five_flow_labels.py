"""Internal integer checks for FIVE_FLOW_LABELS.md. Standard Python 3."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path


def routing(n, arcs, source, sink, goal):
    # Each input arc stores a separate reverse arc. Unit augmentations.
    adj = [[] for _ in range(n)]
    cap = []
    for u, v, k in arcs:
        adj[u].append((v, len(cap)))
        adj[v].append((u, len(cap)+1))
        cap.extend((k, 0))
    for _ in range(goal):
        q = [source]
        prev = {source: None}
        for u in q:
            if u == sink:
                break
            for v, j in adj[u]:
                if cap[j] and v not in prev:
                    q.append(v)
                    prev[v] = u, j
        else:
            return None
        while u != source:
            u, j = prev[u]
            cap[j] -= 1
            cap[j ^ 1] += 1
    return cap[1::2]


def five_flow(n, directed):
    supply = [0]*n
    for u, v in directed:
        supply[u] -= 1
        supply[v] += 1
    arcs = [(u, v, 3) for u, v in directed]
    arcs.extend((n, i, s) for i, s in enumerate(supply) if s > 0)
    arcs.extend((i, n+1, -s) for i, s in enumerate(supply) if s < 0)
    sol = routing(n+2, arcs, n, n+1, sum(max(s, 0) for s in supply))
    if sol is None:
        return False
    check = [0]*n
    for (u, v), x in zip(directed, sol):
        assert 1 <= x+1 <= 4
        check[u] += x+1
        check[v] -= x+1
    assert not any(check)
    return True


def petersen():
    f = [[(i, (i+1) % 5) for i in range(5)],
         [(5+i, 5+(i+2) % 5) for i in range(5)]]
    passed = 0
    for bits in range(32):
        m = [(i, i+5) if bits >> i & 1 else (i+5, i) for i in range(5)]
        all_max = out_max = 0
        for word in product((0, 1), repeat=10):
            delta = [word[u]-word[v] for u, v in m]
            i, o = delta.count(-1), delta.count(1)
            k = sum(word[u] != word[v] for u, v in f[0]+f[1])
            assert k % 2 == 0
            all_max = max(all_max, 5*sum(delta)-3*(i+o+k))
            if i == 0:
                out_max = max(out_max, 2*o-3*k)
        assert all_max == out_max
        passed += int(all_max == 0)
        for a, b in product((1, -1), repeat=2):
            arcs = m + [uv[::a] for uv in f[0]] + [uv[::b] for uv in f[1]]
            assert five_flow(10, arcs) == (all_max == 0)
    print("Petersen passing orientations", passed, "of 32")


def word_bound():
    for q in (4, 8):
        def ball_mask(x):
            return sum(1 << (i*q+j) for i, t in enumerate(centres)
                       for j in range(q//4) if (x ^ t).bit_count() <= j)
        first = [sum(((a & x).bit_count() % 2) << x for x in range(q))
                 for a in range(q)]
        centres = first + [(1 << q)-1-t for t in first]
        assert min((u ^ v).bit_count() for u, v in combinations(centres, 2)) == q//2
        masks = list(map(ball_mask, range(1 << q)))
        for x, y in combinations(range(1 << q), 2):
            assert (masks[x] ^ masks[y]).bit_count() <= (x ^ y).bit_count()
    assert 4*9+2*5 > 4*11
    assert 4*11-(3*9+3*5) == 2


def step(x, k):
    return 9*(x//9) + (x+k) % 9


def graph():
    note = Path(__file__).resolve().parents[1] / "FIVE_FLOW_LABELS.md"
    block = note.read_text(encoding="utf-8").split("~~~text")[1].split("~~~")[0]
    perm = list(map(int, block.split()))
    assert sorted(perm) == list(range(54))
    f = [(i, step(i, 1)) for i in range(54)]
    f += [(54+i, 54+(i+1) % 54) for i in range(54)]
    m = [(u, 54+j) for j, u in enumerate(perm)]
    return f, m


def connectivity(f, m, k=8):
    adj = [set() for _ in range(108)]
    for u, v in f+m:
        adj[u].add(v)
        adj[v].add(u)
    assert all(len(s) == 3 for s in adj)
    girth = 108
    for u, v in f+m:
        todo, paths = [u], {u: [u]}
        for x in todo:
            for y in adj[x]:
                if (x, y) == (u, v) or y in paths:
                    continue
                paths[y] = paths[x]+[y]
                todo.append(y)
        assert len(paths) == 108
        if len(paths[v]) < girth:
            girth = len(paths[v])
            cycle = set(paths[v])
    assert girth == k
    assert sum((u in cycle) != (v in cycle) for u, v in f+m) == k
    assert any(not cycle.intersection(range(i, i+9)) for i in range(0, 54, 9))
    if k == 8:
        sets = [adj[u] | adj[v] for u, v in f+m]
    else:
        sets = [adj[u] | adj[v] | adj[w] for v in range(108)
                for u, w in combinations(adj[v], 2)]
    assert all(len(s) == (6 if k == 8 else 8) for s in sets)
    base = [(u, v, 1) for u in range(108) for v in adj[u]]
    tested = 0
    for a, b in combinations(sets, 2):
        if a & b:
            continue
        arcs = base + [(108, u, k) for u in a] + [(v, 109, k) for v in b]
        assert routing(110, arcs, 108, 109, k) is not None
        tested += 1
    assert tested == {8: 10773, 9: 37260}[k]
    print("girth and cyclic connectivity", k, "disjoint pairs tested", tested)


def components(m, marks):
    adj = {}
    for u, v in m + [(step(x, k), step(x, k+1)) for x in marks for k in (1, 3, 5, 7)]:
        adj.setdefault(u, []).append(v)
        adj.setdefault(v, []).append(u)
    assert {v for v in adj if len(adj[v]) == 1} == set(marks)
    label = {}
    h = 0
    for start in list(marks) + sorted(adj):
        if start in label:
            continue
        label[start] = h, 0
        q = [start]
        for x in q:
            for y in adj[x]:
                want = h, 1-label[x][1]
                if y not in label:
                    label[y] = want
                    q.append(y)
                assert label[y] == want
        h += 1
    return label


def virtual(m, phase):
    order = [x for x, _ in m]
    return [(order[i], order[(i+1) % 54]) for i in range(phase, 54, 2)]


def phase_zero(m):
    # Three identical components. Try both phases independently on each H-cycle.
    p = [0, 2, 4, 1, 7, 5, 8, 6, 3]
    pairs = [(i, 9+j) for i, j in enumerate(p)]
    want = {tuple(sorted((u+t, v+t))) for t in (0, 18, 36) for u, v in pairs}
    assert {tuple(sorted(e)) for e in virtual(m, 0)} == want
    freq = Counter()
    for marks in product(range(9), range(9, 18)):
        comp = components(pairs, marks)
        best = 0
        for bits in range(1 << max(h for h, _ in comp.values())):
            def sign(x):
                h, side = comp[x]
                return side ^ ((bits >> (h-1)) & 1 if h else 0)
            hits = sum(any(sign(step(z, d)) != sign(z) for d in (-1, 1)) for z in marks)
            best = max(best, hits)
        freq[best] += 1
    assert freq == {0: 8, 1: 73}
    print("first phase, best coverage counts per component", dict(freq))


def phase_one(f, m):
    marks = [0, 9, 18, 28, 36, 47]
    n = [(54+i, 54+(i+1) % 54) for i in range(1, 54, 2)]
    comp = components(m+n, marks)
    assert [comp[z] for z in marks] == [(0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (2, 1)]
    assert comp[10] == (3, 0) and comp[27] == (3, 1)
    first = [3, 5, 9, 10]
    label = {v: first[h] ^ (15*s) for v, (h, s) in comp.items()}
    hits = {z for z in marks if any(label[step(z, d)] ^ label[z] == 15 for d in (-1, 1))}
    assert hits == {9, 18, 28, 36}
    assert all(label[u] ^ label[v] == 15 for u, v in m+n)
    passes = []
    for bit in (1, 2, 4, 8):
        directed = [(u, v) if label[u] & bit else (v, u) for u, v in m]
        passes.append(five_flow(108, f+directed))
    assert all(passes)
    print("second phase, covered", sorted(hits), "routing", passes)


def both_phases(f):
    p = [0, 2, 4, 1, 7, 5, 8, 6, 3]
    orbit = []
    i = x = 0
    for _ in range(54):
        orbit.append(9*i+x)
        i, x = (i+1) % 6, (p[x]+5*(i == 5)) % 9
    assert (i, x) == (0, 0) and sorted(orbit) == list(range(54))
    assert orbit[::6] == [0, 5, 1, 8, 2, 6, 3, 4, 7]
    m = [(u, 54+j) for j, u in enumerate(orbit)]
    connectivity(f, m, 9)
    phase_zero(m)
    for phase in (0, 1):
        want = {(9*i+x, 9*((i+1) % 6)+(p[x]+5*(i == 5)) % 9)
                for i in range(phase, 6, 2) for x in range(9)}
        assert set(virtual(m, phase)) == want
        n = [(54+j, 54+(j+1) % 54) for j in range(phase, 54, 2)]
        lab = components(m+n, list(range(0, 54, 9)))
        assert all(lab[u][1] != lab[v][1] for u, v in m+n)
        directed = [(u, v) if lab[u][1] == 0 else (v, u) for u, v in m]
        assert five_flow(108, f+directed)
    print("both phases have maximum coverage three and a successful routing")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the checks")
    petersen()
    word_bound()
    factor, matching = graph()
    connectivity(factor, matching)
    phase_zero(matching)
    phase_one(factor, matching)
    both_phases(factor)
