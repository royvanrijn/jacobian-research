"""Finite controls for FIVE_FLOW_ODD_SIX.md. Python 3.12.3, standard library."""

from itertools import combinations, product
from math import comb

from check_five_flow_signs import route


def require(ok):
    if not ok:
        raise ValueError("failed odd-cycle control")


def connectivity(edges, n, limit):
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    require(all(len(set(row)) == len(row) == 3 for row in adj))
    order = [0]
    parent = {0: None}
    for v in order:
        for u in adj[v]:
            if u not in parent:
                order.append(u)
                parent[u] = v
    require(len(order) == n)
    sub = [1 << i for i in range(n)]
    chords = [0]*n
    j = 0
    for a, b in edges:
        if parent[a] != b and parent[b] != a:
            chords[a] ^= 1 << j
            chords[b] ^= 1 << j
            j += 1
    for v in order[:0:-1]:
        sub[parent[v]] ^= sub[v]
        chords[parent[v]] ^= chords[v]
    require(not chords[0])
    count = 0
    for k in range(1, limit):
        for crossing in combinations(range(1, n), k):
            count += 1
            bits = 0
            for v in crossing:
                bits ^= chords[v]
            if bits.bit_count()+k >= limit:
                continue
            shore = 0
            for v in crossing:
                shore ^= sub[v]
            if 2*shore.bit_count() > n:
                shore ^= (1 << n)-1
            while shore:
                leaf = next((v for v in range(n) if (shore >> v) & 1 and
                             sum((shore >> u) & 1 for u in adj[v]) <= 1), None)
                require(leaf is not None)
                shore ^= 1 << leaf
    require(count == sum(comb(n-1, k) for k in range(1, limit)))
    return count


def example():
    odd = [list(range(v, v+7)) for v in (0, 7, 14, 25, 32, 39)]
    even = [21, 22, 46, 47, 23, 24, 48, 49]
    F = [(u, v) for c in odd+[even] for u, v in zip(c, c[1:]+c[:1])]
    N = [(c[j], c[(j+1) % len(c)]) for c in odd+[even] for j in range(1, len(c), 2)]
    M = [(0, 25), (7, 32), (14, 39), (1, 19), (18, 21), (20, 23),
         (16, 12), (8, 3), (10, 24), (13, 6), (5, 22), (4, 15), (9, 31),
         (11, 45), (2, 37), (17, 41), (27, 38), (29, 44), (34, 40),
         (35, 30), (42, 26), (28, 46), (43, 49), (33, 48), (36, 47)]
    plus = {0, 2, 3, 6, 7, 9, 11, 12, 14, 15, 17, 19, 21, 22, 23, 24,
            26, 28, 30, 33, 36, 38, 40, 43, 44}
    require(sorted(v for e in M for v in e) == list(range(50)))
    require({v for e in N for v in e} == set(range(50))-{c[0] for c in odd})
    checked = connectivity(F+M, 50, 7)
    print("tree cuts", checked)
    require(sum((u < 7) != (v < 7) for u, v in F+M) == 7)
    require([sum((u < 25) != (v < 25) for u, v in g) for g in (M, N, F)] == [7, 4, 4])
    require(len(plus & set(range(25))) == 16 and {14, 40} <= plus and 39 not in plus)
    answers = []
    for mask in range(4):
        b = [1 if v in plus else -1 for v in range(50)]
        for j, edge in enumerate(M[:2]):
            if mask & (1 << j):
                for v in edge:
                    b[v] *= -1
        require(all(b[u] == -b[v] for u, v in M+N))
        word, shore = route(F+M, b)
        if word:
            require(shore is None)
            answers.append(mask)
        else:
            require(sum((u in shore) != (v in shore) for u, v in F+M) in (7, 11))
    require(answers == [1, 2, 3])
    print("passing masks", answers)
    return F, M, N, odd, even


def six_cut():
    odd = [list(range(v, v+7)) for v in range(0, 42, 7)]
    even = list(range(42, 50))
    F = [(u, v) for c in odd+[even] for u, v in zip(c, c[1:]+c[:1])]
    N = [(c[j], c[(j+1) % len(c)]) for c in odd+[even] for j in range(1, len(c), 2)]
    M = [(0, 14), (29, 36), (8, 6), (1, 42), (4, 43), (5, 11), (10, 2),
         (13, 3), (35, 49), (37, 47), (22, 19), (18, 41), (20, 44),
         (24, 46), (26, 33), (32, 17), (34, 15), (38, 7), (16, 21),
         (23, 12), (25, 40), (27, 48), (9, 30), (28, 45), (31, 39)]
    plus = {0, 2, 3, 6, 7, 9, 11, 12, 16, 18, 20, 22, 24, 26, 29, 32,
            34, 35, 37, 39, 40, 42, 43, 45, 48}
    require(sorted(v for e in M for v in e) == list(range(50)))
    require({v for e in N for v in e} == set(range(50))-{c[0] for c in odd})
    checked = connectivity(F+M, 50, 6)
    S = set(range(14)) | {42, 43}
    require([sum((a in S) != (b in S) for a, b in g) for g in (M, N, F)] == [4, 2, 2])
    require(len(S & plus) == 10)
    require((28, 29) in set(F)-set(N) and (35, 36) in set(F)-set(N))
    require((29, 36) in M and (0, 14) in M)
    b = [1 if v in plus else -1 for v in range(50)]
    for flip in range(2):
        require((b[28], b[29], b[36], b[35]) == (-1, 1, -1, 1))
        require(all(b[u] == -b[v] for u, v in M+N))
        word, shore = route(F+M, b)
        if flip:
            require(word is not None and shore is None)
        else:
            require(word is None and sum((u in shore) != (v in shore) for u, v in M+F) == 6)
        b[0], b[14] = -b[0], -b[14]
    print("tree cuts", checked, "six-cut failure then full word")

    # Move the marks on the same graph so that all three paths are edges.
    D = [(0, 14), (29, 36), (23, 12)]
    marks = {v for e in D for v in e}
    require(set(D) <= set(M) and len(marks) == 6)
    cycles = []
    for c in odd:
        i, = (i for i, v in enumerate(c) if v in marks)
        cycles.append(c[i:]+c[:i])
    N = [(c[j], c[(j+1) % len(c)]) for c in cycles+[even] for j in range(1, len(c), 2)]
    require({v for e in N for v in e} == set(range(50))-marks)
    require(sum((u in S) != (v in S) for u, v in N) == 2)
    fixed = {0, 2, 3, 6, 7, 9, 11, 12, 16, 18, 20, 22, 24, 26, 29, 31, 32,
             34, 35, 37, 40, 42, 43, 45, 48} - marks
    for sign, expected in [(1, [3, 4, 6]), (-1, [1, 3, 4])]:
        failures = []
        for mask in range(8):
            b = [sign if v in fixed else -sign for v in range(50)]
            for j, (u, v) in enumerate(D):
                b[u] = -1 if mask & (1 << j) else 1
                b[v] = -b[u]
            require(all(b[u] == -b[v] for u, v in M+N))
            if sign == 1 and mask in (4, 6):
                require(sum(b[v] for v in S) == 4)
            word, shore = route(F+M, b)
            if word is None:
                require(shore is not None)
                failures.append(mask)
            else:
                require(shore is None)
        require(failures == expected)
        print("three marked edges, failing masks", failures)


def arithmetic():
    # b < 3a <= 9 and k < 5b/3. Bounds are deliberately loose.
    found = set()
    for b, t, u, v, r in product(range(1, 10), range(7), range(5), range(5), range(5)):
        kM, kN = b+2*u, b-3+t+2*v
        k = kM+kN+r
        if k >= 6 and kN >= 0 and k % 2 == b % 2 and 5*b > 3*k:
            found.add((k, b, kM, kN, r, t, u, v))
    require(found == {(6, 4, 4, 2, 0, 1, 0, 0), (6, 4, 4, 1, 1, 0, 0, 0),
                      (7, 5, 5, 2, 0, 0, 0, 0), (11, 7, 7, 4, 0, 0, 0, 0)})
    for a in (5, 9):
        single = 9-a
        double = 9-a-2*single
        require(a+4*single+6*double == (-3 if a == 5 else 9))
    for h in product(range(2, 10), repeat=4):
        if sum(h) <= 9:
            require(h.count(2) >= 3)
    # Corner adjacency counts in order 01, 02, 03, 12, 13, 23.
    # Opposite corners are 03 and 12. Each side contains a whole cycle.
    cases = 0
    for a, b, c, d, e, f in product(range(7), repeat=6):
        if b+c+d+e != 6 or a+c+d+f != 6:
            continue
        deg = [a+b+c, a+d+e, b+d+f, c+e+f]
        if min(deg) < 5:
            continue
        if any(deg[i] == deg[j] == 5 for i, j in [(0, 1), (0, 2), (1, 3), (2, 3)]):
            continue
        cases += 1
        require(deg == [6]*4)
    require(cases == 1)
    print("four failure types, cut arithmetic and corners passed")


if __name__ == "__main__":
    arithmetic()
    example()
    six_cut()
