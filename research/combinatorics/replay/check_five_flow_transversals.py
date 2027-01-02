"""Internal integer checks for FIVE_FLOW_TRANSVERSALS.md. Standard Python 3."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path

import check_five_flow_labels as labels


def inequalities():
    outside_marks = {6, 10, 12}
    marks = outside_marks | {3, 5, 9}

    def images(i):
        return {b for b in (2, 4, 8) if (i & 1) and not (i & b)}

    exceptions = []
    for i, j in combinations(range(16), 2):
        slack = (i ^ j).bit_count() - (i in marks) - (j in marks)
        assert slack >= int(i == 0)
        left = len(images(i) ^ images(j)) + (i in outside_marks) + (j in outside_marks)
        if left > (i ^ j).bit_count() + ((i ^ j) & 1):
            exceptions.append((i, j))
    assert exceptions == [(0, 1)]
    assert 3*9+3*10 > 5*11
    # A sign must agree with membership wherever the edge crosses.
    for a, b in combinations(marks, 2):
        if a ^ b == 15:
            continue
        for sign in marks:
            if (sign ^ a) & (a ^ b):
                continue
            assert sign == a or sign == (15 ^ b)
            at, s = (b, 15 ^ sign) if sign == a else (a, sign)
            assert at != s
            for neighbor in range(16):
                if not ((at ^ s) & (at ^ neighbor)):
                    assert not ((at ^ neighbor) & (15 ^ a ^ b))
    # The only candidate overlap needs ten vertices and eleven edges.
    assert [(a, b) for a, b in product((3, 5), repeat=2) if a+b >= 10] == [(5, 5)]
    assert min(a+b+c-1 for a, b, c in product(range(1, 11), repeat=3)
               if min(a+b, a+c, b+c) >= 8) == 11
    print("120 label pairs, one excluded exception, tip constraints and overlap bounds")


def switched(f, m, marks, expected):
    n = [(54+j, 55+j) for j in range(0, 54, 2)]
    n += [(labels.step(x, k), labels.step(x, k+1)) for x in marks for k in (1, 3, 5, 7)]
    assert set(n) <= set(f)
    h = labels.components(m+[(54+j, 55+j) for j in range(0, 54, 2)], marks)

    def flip(x):
        return h[x][0] >= 3

    assert {h[z][0] for z in marks} == {0, 1, 2}
    assert all(flip(x) == flip(y) for x, y in m+n)
    factor = set(f)-set(n)
    factor.update((x, y) for x, y in n if not flip(x))
    factor.update((x, y) for x, y in m if flip(x))
    adj = [set() for _ in range(108)]
    for x, y in factor:
        adj[x].add(y)
        adj[y].add(x)
    assert all(len(s) == 2 for s in adj)
    sizes = []
    left = set(range(108))
    while left:
        comp = [left.pop()]
        for x in comp:
            for y in adj[x]:
                if y in left:
                    left.remove(y)
                    comp.append(y)
        assert len(comp) % 2 == sum(x in marks for x in comp) % 2 == 0
        sizes.append(len(comp))
    assert sorted(sizes) == expected
    print("even factor", sorted(sizes))


def trials(m):
    # Work on the six short cycles after replacing each three-edge path.
    mate = [-1]*54
    for u, v in labels.virtual(m, 0):
        mate[u], mate[v] = v, u
    assert all(mate[mate[i]] == i != mate[i] for i in range(54))
    # For each marking the paths receive labels 3, 5 and 9 at their
    # first ends. Other assignments just permute complementary pairs.
    opts = []
    for z in range(54):
        edge = [(labels.step(z, k), labels.step(z, k+1)) for k in (1, 3, 5, 7)]
        opts.append((z, edge, (labels.step(z, -1), labels.step(z, 1))))
    n = [-1]*54
    count = Counter()
    for chosen in product(*(opts[i:i+9] for i in range(0, 54, 9))):
        for z, edges, _ in chosen:
            n[z] = -1
            for u, v in edges:
                n[u], n[v] = v, u
        # Positions of even parity in a component get the starting label.
        comp = [-1]*54
        parity = [0]*54
        paths = 0
        for z, _, _ in chosen:
            if comp[z] >= 0:
                continue
            x = z
            while x >= 0:
                y = mate[x]
                assert comp[x] == comp[y] == -1
                comp[x] = comp[y] = paths
                parity[y] = 15
                x = n[y]
            paths += 1
        assert paths == 3
        auto = 0
        requests = {}
        for j, (z, _, tips) in enumerate(chosen):
            want = 15 ^ (3, 5, 9)[comp[z]] ^ parity[z]
            for t in tips:
                if comp[t] < 0:
                    i = paths
                    paths += 1
                    x = t
                    while comp[x] < 0:
                        y = mate[x]
                        comp[x] = comp[y] = i
                        parity[y] = 15
                        x = n[y]
                    assert x == t
                h = comp[t]
                phase = want ^ parity[t]
                if h < 3:
                    if phase == (3, 5, 9)[h]:
                        auto |= 1 << j
                else:
                    d = requests.setdefault(h, {})
                    d[phase] = d.get(phase, 0) | (1 << j)
        choices = {auto}
        for d in requests.values():
            choices = {a | b for a in choices for b in d.values()}
        count[max(a.bit_count() for a in choices)] += 1
    print("maximum coverage frequencies", sorted(count.items()))
    assert count == {0: 160537, 1: 268925, 2: 101979}
    assert sum(count.values()) == 9**6 and max(count) == 2


def main():
    inequalities()
    f, m = labels.graph()
    switched(f, m, [0, 9, 18, 27, 37, 45], [108])
    p = (0, 2, 4, 1, 7, 5, 8, 6, 3)
    a = []
    i = x = 0
    for _ in range(54):
        a.append((9*i+x, 54+len(a)))
        i, x = (i+1) % 6, (p[x]+5*(i == 5)) % 9
    switched(f, a, [0, 9, 19, 27, 36, 45], [40, 68])
    note = Path(__file__).resolve().parents[1] / "FIVE_FLOW_TRANSVERSALS.md"
    order = list(map(int, note.read_text(encoding="utf-8").split("~~~text")[1].split("~~~")[0].split()))
    assert sorted(order) == list(range(54))
    m = [(u, 54+j) for j, u in enumerate(order)]
    labels.connectivity(f, m, 9)
    switched(f, m, [0, 9, 18, 32, 38, 49], [28, 80])
    perm = [(4, 8, -1), (2, 1, 1), (5, 1, 1), (0, 2, -1), (3, 8, -1), (1, 3, -1)]
    g = [9*i+(a+b*j) % 9 for i, a, b in perm for j in range(9)]
    assert sorted(g) == list(range(54))
    assert {frozenset((g[u], g[v])) for u, v in labels.virtual(m, 0)} == {
        frozenset(e) for e in labels.virtual(m, 1)}
    trials(m)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the checks")
    main()
