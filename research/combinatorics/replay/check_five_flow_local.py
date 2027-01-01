"""Finite checks for FIVE_FLOW_LOCAL.md. Run with Python 3, assertions enabled."""
from itertools import combinations, product


def patterns():
    """Active zero-sum pairs. At four identify a pair with its complement."""
    counts = []
    for n in range(2, 6):
        indices = set(range(n))
        pairs = set(combinations(range(n), 2))
        words = [w for w in product(range(1, 5), repeat=n) if sum(w) % 5 == 0]
        counts.append(len(words))
        if n == 2:
            assert len(words) == 4
            continue
        if n == 3:
            assert len(words) == 12
            assert all((w[i] + w[j]) % 5 for w in words for i, j in pairs)
            continue
        if n == 4:
            pairs = {e for e in pairs if 0 in e}
            expected = {frozenset(s) for j in range(3)
                        for s in combinations(pairs, j)}
        else:
            expected = {frozenset()}
            for i in indices:
                star = {e for e in pairs if i in e}
                expected.update(frozenset(s) for j in (2, 3)
                                for s in combinations(star, j))
            assert {min(tuple(sorted((a * x) % 5 for x in w))
                        for a in range(1, 5)) for w in words} == {
                            (1, 1, 1, 1, 1), (1, 1, 1, 3, 4), (1, 1, 2, 2, 4)}
        actual = {frozenset((i, j) for i, j in pairs if (w[i] + w[j]) % 5 == 0)
                  for w in words}
        assert actual == expected
    return counts


def subsets(s):
    for j in range(len(s) + 1):
        for row in combinations(s, j):
            yield frozenset(row)


def graph_checks(n, edges):
    vertices = frozenset(range(n))
    nbr = {v: {a + b - v for a, b in edges if v in (a, b)} for v in vertices}
    assert all(len(s) == 3 for s in nbr.values())

    def components(s):
        while s:
            part = {min(s)}
            while more := (set.union(*(nbr[v] for v in part)) & s) - part:
                part |= more
            yield frozenset(part)
            s = s - part

    def exits(s):
        return sum(len(nbr[v] - s) for v in s)

    cuts = [(s, exits(s), len(list(components(s))) == 1) for s in subsets(vertices)]
    valid = ranks = 0
    for positive in subsets(vertices):
        negative = vertices - positive
        plus, minus = [list(components(s)) for s in (positive, negative)]
        if any(len(s) > 3 or exits(s) != len(s) + 2 for s in plus + minus):
            continue
        valid += 1
        matching = all(len(s) <= 2 for s in plus + minus)
        hall = 0
        for group in subsets(minus):
            near = set().union(*(nbr[v] for h in group for v in h))
            lhs = sum(3 - len(h) for h in group)
            rhs = sum(3 - len(h) for h in plus if h & near)
            hall = max(hall, lhs - rhs)
        best = 0
        for s, c, connected in cuts:
            defect = 5 * (len(s & positive) - len(s & negative)) - 3 * c
            assert defect % 2 == 0
            best = max(best, defect // 2)
            if matching and connected:
                q = (len(s) - c) // 2 + 1
                a = sum(not (nbr[v] & positive & s) for v in s & positive)
                t = sum(len(nbr[v] - s) for v in s & negative)
                d = sum(len(nbr[v] & s & negative) for v in s & negative) // 2
                assert defect // 2 == q - 1 - a - 2 * (t + d)
                ranks += 1
        assert best == hall
    return valid, ranks


def traces(h):
    """Both signs of the current, including outward prefixes at both ends."""
    cycle = [(0, 1), (1, 2), (2, 3), (3, 0)]
    paths = cycle + [(0, 2), (1, 3)]
    terminals = frozenset(range(4))
    for sign in (-1, 1):
        ports = {}
        divergence = [0] * 4
        for edge in paths:
            u, v = edge
            period = [1, -1] if edge in cycle else [1, -1, -1, 1]
            current = [-sign if edge in cycle else 0]
            for b in period * h:
                current.append(current[-1] + 2 * sign * b)
                assert current[-1] - current[-2] + 3 * sign * b == 5 * sign * b
            divergence[u] += current[0]
            divergence[v] -= current[-1]
            target = 1 if edge in cycle else 2
            assert min(current) == -target and max(current) == target
            size = len(current) - 1
            first = current.index(target)
            last = size - current[::-1].index(-target)
            assert first <= last
            ports[edge] = (first, last, size, 3 - target)
        assert not any(divergence)
        witnesses = {}
        for s in subsets(terminals):
            weight = 0
            used = set(s)
            for edge, (first, last, size, cost) in ports.items():
                u, v = edge
                if (u in s) != (v in s):
                    weight += cost
                start = 0 if u in s else last
                stop = size if v in s else first
                used.update((edge, i) for i in range(start, stop))
            if len(s) % 2:
                assert weight == 5
            if len(s) == 2:
                assert weight in (6, 8)
                witnesses[s] = used
        for triple in combinations(terminals, 3):
            assert not set.intersection(*(witnesses[frozenset(pair)]
                                          for pair in combinations(triple, 2)))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    print("nonzero zero-sum words, lengths 2 to 5", patterns())
    graphs = {
        "K4": (4, list(combinations(range(4), 2))),
        "K3,3": (6, list(product(range(3), range(3, 6)))),
        "Petersen": (10, [(i, (i + 1) % 5) for i in range(5)]
                     + [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
                     + [(i, 5 + i) for i in range(5)])}
    for graph, args in graphs.items():
        valid, ranks = graph_checks(*args)
        print(graph, "Hall signings", valid, "rank checks", ranks)
    for h in range(3, 13):
        traces(h)
    print("checked both current directions at h = 3 through 12")


if __name__ == "__main__":
    main()
