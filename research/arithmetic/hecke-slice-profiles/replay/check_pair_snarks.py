"""Two-row separation on snarks. Python 3.10+, no external packages."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
from check_pair_transfer import K, L, TARGETS, copy, planes, project
from check_snark_transfer import POLES, covers

WORD = """
K543210 K512034 K325401 K432510 K504321 K043152 K132045
L452103 L543210 L543201 L543102 L542310 L542301 L541302
L541203 L540123 L532104 L531204 L451320 L450321 L450312
L432105 L431205 L423510 L423501 L421503 L413502 L352410
L352401 L351402 L350214 L340215 L312504 L312405 L251403
L251304 L241305 K534210 K524310 K425310 K415320 K305421
K215430 K205431 K105432
""".split()
CUT = {'K': (0, 18), 'L': (2, 20)}
ORDER = {
    'K': (1, 2, 3, 21, 8, 9, 22, 7, 27, 4, 5, 6, 26, 23, 28, 10, 11, 12,
          13, 29, 14, 15, 25, 16, 17, 24, 0, 19, 20, 18),
    'L': (2, 7, 10, 12, 1, 6, 9, 3, 4, 8, 0, 5, 11, 13)
}


def open_piece(g, cut):
    edges = [e[:2] for i, e in enumerate(g) if i not in cut]
    ports = [v for i in cut for v in g[i][:2]]
    return edges, ports


def geometry(g, cut):
    # No cut of at most three in the closed graph except a vertex star.
    n = len(g)*2//3
    for omit in combinations(range(len(g)), 3):
        if set.intersection(*(set(g[i][:2]) for i in omit)):
            continue
        parent = list(range(n))
        for i, (a, b, t) in enumerate(g):
            if i not in omit and parent[a] != parent[b]:
                parent = [parent[a] if v == parent[b] else v for v in parent]
        assert len(set(parent)) == 1
    es, ports = open_piece(g, cut)
    assert len(set(ports)) == 4
    adj = [{a ^ b ^ v for a, b in es if v in (a, b)} for v in range(n)]
    assert all(not adj[a] & adj[b] for a, b in es)
    assert all(len(adj[a] & adj[b]) < 2 for a, b in combinations(range(n), 2))


def rows(g, name, second):
    # Two masks of slots on the two incoming edges, output unrestricted.
    es, ports = open_piece(g, CUT[name])
    order = ORDER[name]
    n = len(order)
    assert set(order) == set(range(n))
    es += [(u, n+i) for i, u in enumerate(ports)]
    x, y = 1 << (len(es)-4), 1 << (len(es)-3)
    seen = x | y
    start = [(x if 3 >> i & 1 else 0) | (y if second >> i & 1 else 0)
             for i in range(6)]
    states = Counter({tuple(sorted(start)): 1})
    for v in order:
        inc = [1 << i for i, e in enumerate(es) if v in e]
        before = sum(inc) & seen
        new = [t for t in inc if not t & seen]
        assert before and len(inc) == 3
        seen |= sum(inc)
        out = Counter()
        for row, count in states.items():
            free = [i for i, r in enumerate(row) if not r & before]
            if len(free) != 2*len(new):
                continue
            b = [r & ~before for r in row]
            if len(new) == 2:
                for pair in combinations(free, 2):
                    a = b.copy()
                    for i in free:
                        a[i] |= new[int(i in pair)]
                    out[tuple(sorted(a))] += count
            else:
                for i in free:
                    b[i] |= new[0]
                out[tuple(sorted(b))] += count
        states = out
    return sum(states.values())


@lru_cache(None)
def triangles(q, w):
    # The i-th port of a vertex gets the edge opposite triangle slot t[i].
    return tuple(tuple((1 << t[i-1]) | (1 << t[i-2]) for i in range(3))
                 for t in permutations(range(5), 3)
                 if all(w[t[i-1]] ^ w[t[i-2]] == q[i] for i in range(3)))


def exists(g, cut, z, target, avoid_fifth=False):
    # Do not constrain the two halves of a cut edge to agree.
    w = tuple(map(int, target))
    q = project(g, z)
    incidences = [[i for i, (a, b, _) in enumerate(g) if v in (a, b)]
                  for v in range(len(g)*2//3)]
    choices = []
    arcs = []
    for v, inc in enumerate(incidences):
        dom = triangles(tuple(q[i] for i in inc), w)
        if avoid_fifth:
            dom = [t for t in dom if all(not t[k] & 16 for k, i in enumerate(inc)
                                         if i in (0, 2))]
        choices.append(dom)
        for k, i in enumerate(inc):
            if i not in cut:
                u = v ^ g[i][0] ^ g[i][1]
                arcs.append((v, k, u, incidences[u].index(i)))

    def solve(h):
        if not all(h):
            return False
        while True:
            changed = False
            for v, k, u, j in arcs:
                allowed = {t[j] for t in h[u]}
                new = [t for t in h[v] if t[k] in allowed]
                if not new:
                    return False
                if len(new) < len(h[v]):
                    h[v] = new
                    changed = True
            if not changed:
                break
        if all(len(row) == 1 for row in h):
            return True
        i = min((len(row), v) for v, row in enumerate(h) if len(row) > 1)[1]
        return any(solve(h[:i] + [[t]] + h[i+1:]) for t in h[i])

    return solve(choices)


def run():
    assert Counter(t[0] for t in WORD) == {'K': 15, 'L': 30}
    for graph, name, totals in [(K, 'K', (662760, 434292, 371810)),
                                (L, 'L', (1086, 561, 351))]:
        geometry(graph, CUT[name])
        counts = tuple(rows(graph, name, b) for b in (3, 5, 12))
        print(name, counts)
        assert counts == totals
    for name, totals in [('X', (114, 12, 8)), ('Y', (48, 24, 56))]:
        tables = [list(covers(*POLES[name], 3, b)) for b in (3, 5, 12)]
        assert tuple(map(len, tables)) == totals
        if name == 'X':
            assert len({c[-1] for c in tables[0]}) == 15
            assert {c[-1] for c in tables[0] if set(c) <= {3, 12, 48}} == {3, 12, 48}
    # Petersen, with the two edges that open into Y in positions 0 and 2.
    e = ([(i, (i+1) % 5) for i in range(5)] + [(i, 5+i) for i in range(5)]
         + [(5+i, 5+(i+2) % 5) for i in range(5)])
    ms = [m for m in combinations(range(15), 5) if len({v for i in m for v in e[i]}) == 10]
    p = [(a, b, sum(1 << i for i, t in enumerate(ms) if j in t))
         for j, (a, b) in enumerate(e)]
    assert len(ms) == 6 and len({t for a, b, t in p}) == 15
    for n in (1, 2, 3):
        for s in combinations(range(6), n):
            z = tuple(int(i in s) for i in range(6))
            assert exists(p, (), z, '00011' if n < 3 else '00001', n < 3)
    print('X and Y counts, X colours and Petersen projections at both ends passed')
    pieces = [(copy(t), CUT[t[0]]) for t in WORD]
    assert len(list(planes())) == 155
    for z in planes():
        for w in TARGETS:
            assert any(not exists(g, cut, z, w) for g, cut in pieces), (z, w)
    print('155 planes times seven targets obstructed with free ends')


if __name__ == '__main__':
    assert __debug__
    run()
