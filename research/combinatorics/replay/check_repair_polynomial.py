"""Finite part of REPAIR_POLYNOMIAL.md. CPython 3.12.3, no -O."""
from collections import Counter, defaultdict
from itertools import combinations

FACES = """
012 013 124 025 035 136 147 248 258 359 36a 16b 17b 478
589 39a 6ac 6bd 7be 789 9af acf 6cd bde 79e 9ef cdf def
"""
BLOCK = [tuple(int(d, 16) for d in word) for word in FACES.split()]
START = list(map(int, "0122010230133012"))
U, V, LEFT, RIGHT = 6, 13, 11, 12

RING = """
124 025 036 137 148 249 25a 056 36a 37a 178 48b 49b 29c
2ac 56a 7ad 78e 8bf 9bg 9cg acd 7de 8ef bfg cdg def dfg
hij 3hi 2ij hjk 3hk 3il 2im 2jk 03k 3ln ilo imo 2mp 02k 3nq lnr
lor mos mpt 12p 13q nqu nru ors mst ptu 1pq pqu rsu stu
"""
DISKS = [tuple(int(d, 31) for d in word) for word in RING.split()]
DISK_START = list(map(int, "1002120323102013101233200311312"))

# Every two decimal digits in a triple give one vertex label.
LARGE = """
000102 000103 010204 000205 000306 010407 020408 020508 000506 030609 011036 010712
040713 040813 050814 050614 060943 030916 101617 101740 011236 071216 070913 081314
061445 091349 070916 121617 121734 131445 182052 161820 011854 202158 162021 161822
011823 012154 101621 162224 182225 182325 012326 011021 162427 222428 222528 232529
232661 010326 031627 242731 242831 252829 232963 263167 032627 262731 282931 293163
113233 113234 323335 113336 111234 323437 323537 333538 333638 111236 173437 353739
353839 363840 173739 383940 103640 173940 154142 154143 414244 154245 061543 414346
414446 424447 424547 061545 094346 444648 444748 454749 094648 474849 134549 094849
195051 195052 505153 195154 181952 505255 505355 515356 515456 181954 205255 535557
535657 545658 205557 565758 215458 205758 305960 305961 596062 306063 233061 596164
596264 606265 606365 233063 266164 626466 626566 636567 266466 656667 316367 266667
"""
FIVE = [tuple(int(t[j:j+2]) for j in (0, 2, 4)) for t in LARGE.split()]
WORDS_68 = (
    "30102023311010112010033200311332233021123320132032213021321100312210",
    "30112021331030112010030233301032231023123300231102213021321100312210",
    "30221102333030231030022230301332211023321122310012231013213100312210",
)
WORDS_31 = (
    "1002320121302031301233200311312",
    "0011323310022120303230031322310",
    "0021312211300102320132133320201",
)


HIGH_31 = (
    "0011332210022130303230031322320",
    "3022301120311230331010033312120",
)
HIGH_68 = (
    "30113022201011333220021100322331133220013211003213213331021022301102",
    "30223011133130220123323120311330200123320100332102120012310012321021",
)


def edge(u, v):
    return min(u, v), max(u, v)


def components(edges, vertices=()):
    adj = defaultdict(set)
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    remaining = set(adj) | set(vertices)
    while remaining:
        part = {remaining.pop()}
        todo = list(part)
        for u in todo:
            todo.extend(adj[u] - part)
            part.update(adj[u])
        remaining.difference_update(part)
        yield part


def cycles(edges):
    assert set(Counter(u for pair in edges for u in pair).values()) <= {2}
    return list(components(edges))


def sphere(faces, start, mark):
    """Check a connected closed triangulated surface of Euler characteristic two."""
    n = len(start)
    assert set(start) <= set(range(4))
    assert len({tuple(sorted(f)) for f in faces}) == len(faces)
    sides = defaultdict(list)
    links = defaultdict(set)
    for i, face in enumerate(faces):
        assert len(set(face)) == len(face) == 3
        for a, b in combinations(face, 2):
            sides[edge(a, b)].append(i)
            c, = set(face) - {a, b}
            links[c].add(edge(a, b))
    assert set(links) == set(range(n))
    assert all(len(indices) == 2 for indices in sides.values())
    assert all(len(cycles(link)) == 1 for link in links.values())
    assert list(components(sides)) == [set(range(n))]
    assert n - len(sides) + len(faces) == 2
    assert {e for e in sides if start[e[0]] == start[e[1]]} == {mark}
    dual = {e: tuple(indices) for e, indices in sides.items()}
    assert len(set(dual.values())) == len(dual)
    return dual


def matchings(neighbours, remaining):
    if not remaining:
        yield set()
        return
    u = min(remaining)
    for v in neighbours[u] & remaining:
        for rest in matchings(neighbours, remaining - {u, v}):
            yield rest | {(u, v)}


def dual_count(dual, start, ends, lengths, mark):
    edges = set(dual.values())
    neighbours = defaultdict(set)
    for i, j in edges:
        neighbours[i].add(j)
        neighbours[j].add(i)
    assert all(len(row) == 3 for row in neighbours.values())
    marked = dual[mark]
    m = {d for (i, j), d in dual.items() if (start[i] ^ start[j]) & 1 == 0}
    assert Counter(i for a in m for i in a) == Counter(set(neighbours))
    parts = cycles(edges - m)
    assert sorted(map(len, parts)) == lengths
    odd = [part for part in parts if len(part) % 2]
    assert len(odd) == 2 and marked in m
    assert all(len(set(marked) & part) == 1 for part in odd)

    table, keep = Counter(), Counter()
    total = good = 0
    for p in matchings(neighbours, set(neighbours)):
        total += 1
        comp = cycles(edges - p)
        if any(len(part) % 2 for part in comp):
            continue
        good += 1
        k = len(cycles(m ^ p))
        if marked in p:
            keep[k] += 1 << len(comp)
            continue
        turns = []
        for t in ends:
            j, = [j for j, u in enumerate(mark) if dual[edge(u, t)] in p]
            turns.append(j)
        table[(*turns, k - 1)] += 1 << (len(comp) - 1)
    return table, keep, total, good


def primal_count(dual, start, ends, mark):
    """Fix colours 0,1 on U,V. Count by components of the difference bit."""
    n = len(start)
    neighbours = [set() for _ in range(n)]
    for i, j in dual:
        neighbours[i].add(j)
        neighbours[j].add(i)
    colour = {mark[0]: 0, mark[1]: 1}
    table = Counter()

    def extend():
        if len(colour) == n:
            d = [(colour[i] ^ start[i]) & 1 for i in range(n)]
            same = [(i, j) for i, j in dual if d[i] == d[j]]
            # Include isolated vertices as singleton components.
            count = len(list(components(same, range(n))))
            table[(*(colour[t] & 1 for t in ends), count - 2)] += 1
            return
        i = min(set(range(n)) - colour.keys())
        for a in set(range(4)) - {colour[j] for j in neighbours[i] if j in colour}:
            colour[i] = a
            extend()
            del colour[i]

    extend()
    return table


def double(swap):
    """Identify the two right faces. Swapping U,V gives the obstruction."""
    rename = {U: V if swap else U, V: U if swap else V, RIGHT: RIGHT}
    start = START.copy()
    for i, a in enumerate(START):
        if i not in rename:
            rename[i] = len(start)
            start.append(a)
    rest = [t for t in BLOCK if set(t) != {U, V, RIGHT}]
    return rest + [tuple(rename[i] for i in t) for t in rest], start, (LEFT, rename[LEFT])


def product(table, swap):
    result = Counter()
    for (i, j, a), p in table.items():
        for (k, l, b), q in table.items():
            if j == (l ^ swap):
                # Record the exposed turn in the first block's order.
                result[i, k ^ swap, a + b] += p * q
    return result


def shore_counts(dual, start, side, boundary):
    """Count internal loops and retain the two systems of open paths."""
    rim = [dual[edge(i, j)] for i, j in zip(boundary, boundary[1:] + boundary[:1])]
    assert set(rim) == {e for e in dual.values() if len(set(e) & side) == 1}
    ends = [next(i for i in e if i in side) for e in rim]
    assert len(set(ends)) == 4
    m = {d for (i, j), d in dual.items() if (start[i] ^ start[j]) & 1 == 0}
    assert [d in m for d in rim] == [True, True, False, False]
    edges = {e for e in dual.values() if set(e) <= side}
    neighbours = defaultdict(set)
    for i, j in edges:
        neighbours[i].add(j)
        neighbours[j].add(i)

    def paths(selected, ports):
        degree = Counter(i for e in selected for i in e)
        assert all(d <= 2 for d in degree.values())
        assert {i for i in degree if degree[i] == 1} == {ends[j] for j in ports}
        loops, pairs = [], []
        for part in components(selected):
            pair = [j for j in ports if ends[j] in part]
            if pair:
                a, b = sorted(pair)
                pairs.append((a, b, len(part) % 2))
            else:
                loops.append(len(part))
        return loops, tuple(sorted(pairs))

    rows, counts = {}, Counter()
    for size in (0, 2, 4):
        for subset in combinations(range(4), size):
            total = even = free = both = 0
            remaining = side - {ends[j] for j in subset}
            for p in matchings(neighbours, remaining):
                total += 1
                f, fp = paths(edges - p, set(range(4)) - set(subset))
                d, dp = paths((m & edges) ^ p, {0, 1} ^ set(subset))
                ok = all(n % 2 == 0 for n in f)
                even += ok
                free += not d
                both += ok and not d
                if ok:
                    counts[subset, fp, dp, len(d)] += 1 << len(f)
            rows[subset] = total, even, free, both
    return [rows[s] for s in [(), (1, 2), (1, 3), (2, 3)]], counts


def close_paths(left, right):
    """Glue two pairings. A repeated pair also forms one cycle."""
    paths = left + right
    for part in components((i, j) for i, j, _ in paths):
        yield sum(parity for i, _, parity in paths if i in part) % 2


def join(left, right):
    z, keep = Counter(), Counter()
    for (s, f, d, k), a in left.items():
        for (t, g, h, l), b in right.items():
            if s != t:
                continue
            comp = list(close_paths(f, g))
            if any(comp):
                continue
            target = keep if 0 in s else z
            target[k + l + len(list(close_paths(d, h)))] += a * b * (1 << len(comp))
    return z, keep


def chain_block(faces, words, mark, ends, lengths, first_cost=2):
    a, b, c = [list(map(int, word)) for word in words]
    dual = sphere(faces, a, mark)
    assert {t for t in combinations(range(len(a)), 3)
            if all(e in dual for e in combinations(t, 2))} == set(faces)
    assert edge(*ends) not in dual
    assert {faces[j] for j in dual[mark]} == {tuple(sorted((*mark, i))) for i in ends}
    assert [[word[i] for i in mark + ends] for word in (a, b, c)] == [
        [0, 0, 3, 3], [0, 1, 3, 3], [0, 2, 3, 3]]

    def factor(word):
        assert len(word) == len(a) and set(word) <= set(range(4))
        f = {d for (i, j), d in dual.items() if (word[i] ^ word[j]) & 1}
        assert Counter(i for d in f for i in d) == Counter({i: 2 for i in range(len(faces))})
        return f

    start = factor(a)
    assert sorted(map(len, cycles(start))) == lengths
    assert all(len(set(dual[mark]) & part) == 1 for part in cycles(start) if len(part) % 2)
    for word, cost in [(b, first_cost), (c, 1)]:
        assert all(word[i] != word[j] for i, j in dual)
        result = factor(word)
        assert all(len(part) % 2 == 0 for part in cycles(result))
        assert len(cycles(start ^ result)) == cost
    return dual


def verify_chains(faces, words, high, mark, ends):
    """Assemble two chains. Check the original start and both mixed projections."""
    swap = str.maketrans('12', '21')
    palettes = [words, (words[0].translate(swap), *high)]
    n = len(words[0])
    lengths = [4, 11, 11, 32] if n == 31 else [8, 8, 11, 21, 22, 22, 40]
    chain_block(faces, palettes[1], mark, ends, lengths, first_cost=1)
    disk = [f for f in faces if not set(mark) <= set(f)]
    u, w, v, s, t = range(5)
    for k in (1, 2, 4):
        order = 2 * (n - 3) * k + 3
        fresh = iter(range(5, order))
        triangles = [(u, v, s), (u, v, t)]
        pieces = []
        for chain, (a, b) in enumerate(((u, w), (w, v))):
            left = s
            for i in range(k):
                right = t if i + 1 == k else next(fresh)
                label = dict(zip(mark + ends, (a, b, left, right)))
                for j in range(n):
                    if j not in label:
                        label[j] = next(fresh)
                pieces.append((chain, i, label))
                triangles.extend(tuple(label[j] for j in f) for f in disk)
                left = right
        assert next(fresh, None) is None

        def colour(mixed, choice):
            result = [None] * order
            for chain, i, label in pieces:
                # The high projection is read by swapping the two bits globally.
                use_high = mixed != 0 and (i < k // 2) == (mixed == 2)
                word = palettes[use_high][choice if chain else 0]
                for j, index in label.items():
                    assert result[index] in (None, int(word[j]))
                    result[index] = int(word[j])
            return result

        dual = sphere(triangles, colour(0, 0), (u, v))
        adj = [set() for _ in range(order)]
        for a, b in dual:
            adj[a].add(b)
            adj[b].add(a)
        assert all(len(adj[a] & adj[b]) == 2 for a, b in dual)
        assert min(map(len, adj)) == (5 if n == 68 else 4)
        e = dual[u, v]

        def factor(colours):
            f = {d for (i, j), d in dual.items() if (colours[i] ^ colours[j]) & 1}
            assert Counter(i for d in f for i in d) == Counter({i: 2 for i in range(len(triangles))})
            return f

        for mixed in ((0,) if k == 1 else (0, 1, 2)):
            start = colour(mixed, 0)
            if mixed == 2:
                assert start == [(0, 2, 1, 3)[j] for j in colour(1, 0)]
            assert {d for (i, j), d in dual.items() if start[i] == start[j]} == {e}
            m = factor(start)
            odd = [part for part in cycles(m) if len(part) % 2]
            assert len(odd) == 2 and all(len(set(e) & part) == 1 for part in odd)
            for choice, expected in ((1, (k // 2 if mixed else k) + 1), (2, k)):
                target = colour(mixed, choice)
                assert all(target[i] != target[j] for i, j in dual)
                p = factor(target)
                assert (e in p) == (choice == 1)
                assert all(len(part) % 2 == 0 for part in cycles(p))
                assert len(cycles(m ^ p)) == expected


def check(faces, start, ends, lengths, mark=(U, V)):
    dual = sphere(faces, start, mark)
    table, keep, total, good = dual_count(dual, start, ends, lengths, mark)
    assert table == primal_count(dual, start, ends, mark)
    poly = Counter()
    for (_, _, d), value in table.items():
        poly[d + 1] += 2 * value
    assert keep and sum(poly.values()) == 2 * sum(keep.values())
    print(len(start), 'vertices, matchings', total, 'good', good,
          'Z', dict(sorted(poly.items())), 'keeping e', dict(sorted(keep.items())))
    return table, poly, keep, (total, good)


def main():
    if not __debug__:
        raise RuntimeError("run without -O")
    t, z, keep, counts = check(BLOCK, START, (LEFT, RIGHT), [7, 8, 13])
    assert counts == (96, 38)
    assert t == {(0, 0, 1): 12, (0, 0, 2): 2, (0, 1, 0): 2, (0, 1, 1): 2,
                 (1, 0, 1): 4, (1, 1, 0): 8, (1, 1, 1): 6}
    assert z == {1: 20, 2: 48, 3: 4} and keep == {1: 24, 2: 12}
    for swap in (False, True):
        table, z, keep, counts = check(*double(swap), [8, 8, 12, 13, 13])
        assert counts == (3216, 481 if swap else 482)
        assert table == product(t, swap)
        assert keep == {2: 288, 3: 288, 4: 72}
        if swap:
            assert z == {2: 640, 3: 592, 4: 64}
        else:
            assert z == {1: 200, 2: 320, 3: 640, 4: 128, 5: 8}

    dual = chain_block(DISKS, WORDS_31, (1, 2), (4, 25), [8, 25, 25])
    assert all((int(i) ^ j) & 1 == 0 for i, j in zip(WORDS_31[0], DISK_START, strict=True))
    left, first = shore_counts(dual, DISK_START, set(range(28)), (2, 1, 3, 0))
    right, second = shore_counts(dual, DISK_START, set(range(28, 58)), (2, 1, 3, 0))
    assert left == [
        (72, 48, 8, 0), (31, 23, 9, 7), (23, 16, 9, 7), (12, 7, 8, 6)]
    assert right == [
        (66, 46, 19, 12), (38, 21, 8, 0), (34, 15, 8, 0), (54, 24, 11, 0)]
    _, z, keep, counts = check(DISKS, DISK_START, (4, 25), [8, 25, 25], (1, 2))
    assert counts == (10642, 3630) and join(first, second) == (z, keep)
    assert z == {2: 2672, 3: 7536, 4: 6656, 5: 2512, 6: 272} and keep[1] == 448

    dual = chain_block(FIVE, WORDS_68, (1, 3), (0, 26), [28, 51, 53])
    assert min(Counter(i for e in dual for i in e).values()) == 5
    start = list(map(int, WORDS_68[0]))
    side = set(range(30)) | set(range(60, 96))
    left, first = shore_counts(dual, start, side, (1, 3, 16, 10))
    right, second = shore_counts(dual, start, set(range(132)) - side, (1, 3, 16, 10))
    assert left == [
        (20796, 7040, 38, 0), (2784, 1192, 156, 50),
        (4746, 2212, 84, 34), (8221, 3040, 107, 68)]
    assert right == [
        (14917, 4937, 85, 32), (5034, 1686, 107, 0),
        (4476, 1074, 79, 0), (10716, 2592, 58, 0)]
    z, keep = join(first, second)
    assert min(z) == 2 and z[2] == 486264 and keep[1] == 36056
    assert sum(z.values()) == 2 * sum(keep.values())
    print('68 vertices, Z', dict(sorted(z.items())), 'keeping e', dict(sorted(keep.items())))

    verify_chains(DISKS, WORDS_31, HIGH_31, (1, 2), (4, 25))
    verify_chains(FIVE, WORDS_68, HIGH_68, (1, 3), (0, 26))
    print("Both chains at lengths 1, 2, 4 and mixed projections at 2, 4 pass.")


if __name__ == "__main__":
    main()
