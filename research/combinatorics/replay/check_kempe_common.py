"""Two counterexamples to a shared exterior coordinate. See KEMPE_COMMON.md."""
from collections import Counter
from itertools import combinations
from string import ascii_letters

from check_kempe_cuts import complete, components, vertices
from check_kempe_five import verify_surface

V = ascii_letters.index("q")
CENTRE = 1 << V
RIM = "hpArB"

# Lists of neighbours in cyclic order, followed by the deletion word with
# value 3 at q to record the two proposed bits there.
EXAMPLES = {
    42: (
        "ciHICdDP,dlKeLC,aijkmP,aCblD,bKJOL,nowyE,hpyEvK,gpqBizJK,acjsBhzH,"
        "cistk,cjtum,bdDMnvK,ckuNGP,foMlvE,fnMNw,ghqAwy,hpArB,qAxsB,ijtxrB,"
        "jkuxs,kmNwxt,gEnlK,foNuxApy,rstuwA,fwpgE,hiHFOJ,pqrxw,hisrq,adbLI,"
        "adlMGP,fnvgy,zHILO,mNMDP,aizFI,aCLFH,eKhzO,beJhgvl,beOFIC,lnoNGD,"
        "muwoMG,eJzFL,acmGD",
        "032210013130121233202131120011302130223033",
    ),
    43: (
        "deELC,ghJOLE,ijklCQH,aemlC,admnfE,enMogE,bhpofE,bgpqBiJ,cjsBhJzH,"
        "cistk,cjtuvl,ckvDmdC,denDl,efMDm,fgpKNM,ghqAwKo,hpArB,qAxsB,ijtxrB,"
        "jkuxs,ktxwv,klDPIwu,pAxuvIyK,rstuwA,wIGNK,iHFOJ,pqrxw,hisrq,adlcQL,"
        "lmnMPv,aefgbL,zHQLO,yIPMN,cizFQ,vwyGP,bhizO,opwyN,aCQFObE,fnDPGNo,"
        "oKyGM,bJzFL,vDMGI,cCLFH",
        "3322010131301332332021310000122211221002133",
    ),
}


def mask(letters):
    return sum(1 << ascii_letters.index(ch) for ch in letters)


def bits(word):
    assert set(word) == set("0123")
    return tuple(sum(1 << i for i, c in enumerate(word) if int(c) & k)
                 for k in (1, 2))


def proper(adj, domain, a, b):
    for i in vertices(domain):
        same_a = a if a >> i & 1 else ~a
        same_b = b if b >> i & 1 else ~b
        if adj[i] & domain & same_a & same_b:
            return False
    return True


def instance(n):
    rows, word = EXAMPLES[n]
    rows = rows.split(",")
    assert len(rows) == len(word) == n and rows[V] == RIM
    links = [list(map(ascii_letters.index, row)) for row in rows]
    faces = {tuple(sorted((i, j, row[k - 1]))) for i, row in enumerate(links)
             for k, j in enumerate(row)}
    assert verify_surface(faces) == list(map(set, links))
    assert all(len(set(row)) == len(row) for row in links)
    adj = list(map(mask, rows))
    all_v = (1 << n) - 1
    x, y = bits(word)
    assert proper(adj, all_v ^ CENTRE, x, y)
    assert word[V] == "3" and "".join(word[i] for i in links[V]) == "12030"
    assert (x & adj[V], y & adj[V]) == (mask("hr"), mask("pr"))
    for a in (x, y):
        marks = a & adj[V]
        assert any(p & marks == marks for p in components(adj, a ^ CENTRE))
        assert next(complete(adj, a), None) is None
    inner = CENTRE | adj[V]
    exterior = all_v ^ inner
    degrees = [len(links[j]) for j in links[V]]
    assert degrees == ([8, 6, 5, 5, 5] if n == 42 else [7, 7, 5, 5, 5])
    ring = "gKJzisxwy" if n == 42 else "bgoKwxsiJ"
    boundary = mask(ring)
    assert boundary.bit_count() == len(ring) == 9
    for j, ch in enumerate(ring):
        assert adj[ascii_letters.index(ch)] & boundary == mask(ring[j - 1] + ring[(j + 1) % 9])
    assert all(bool(adj[i] & inner) == bool(boundary >> i & 1)
               for i in vertices(exterior))
    edge_count = Counter((1 << i) | (1 << j) for f in faces
                         if all(exterior >> k & 1 for k in f)
                         for i, j in combinations(f, 2))
    assert all(edge_count[(1 << i) | (1 << j)] == (1 if boundary >> i & boundary >> j & 1 else 2)
               for i in vertices(exterior) for j in vertices(adj[i] & exterior))
    assert len(list(components(adj, exterior))) == 1
    return adj, exterior, x, y


def parts(adj, domain, a):
    yield from components(adj, domain & a)
    yield from components(adj, domain & ~a)


def flips(adj, domain, a):
    """All sums of equal-a components modulo complement."""
    it = parts(adj, domain, a)
    next(it)
    choices = [0]
    for p in it:
        choices += [q | p for q in choices]
    return choices


def subsets(domain):
    s = domain
    while s:
        yield s
        s = (s - 1) & domain
    yield 0


def switch_search(adj, exterior, x, y):
    """Every t compatible with x, then every z compatible with t on E."""
    all_v = (1 << len(adj)) - 1
    sizes, differences = [], set()
    for f in flips(adj, exterior, x):
        t = y ^ f
        assert proper(adj, exterior, x, t)
        choices = flips(adj, exterior, t)
        sizes.append(len(choices))
        differences.update(min(d, d ^ exterior) for d in choices)
    targets = set()
    for d in differences:
        for b in subsets(all_v ^ exterior):
            z = x ^ d ^ b
            if next(complete(adj, z), None) is not None:
                targets.add(z if z & CENTRE else z ^ all_v)
    return sorted(sizes), len(differences), targets


def projections(adj):
    """Enumerate proper full colourings up to palette, project three ways."""
    remaining = ((1 << len(adj)) - 1) ^ CENTRE
    order = []
    while remaining:
        j = max(vertices(remaining),
                key=lambda i: ((adj[i] & ~remaining).bit_count(), adj[i].bit_count()))
        order.append(j)
        remaining ^= 1 << j
    colours = [CENTRE, 0, 0, 0]
    targets = set()

    def extend(i, used):
        if i == len(order):
            assert used == 4
            targets.update(colours[0] | p for p in colours[1:])
            return 1
        j = order[i]
        total = 0
        for k in range(min(used + 1, 4)):
            if not adj[j] & colours[k]:
                colours[k] |= 1 << j
                total += extend(i + 1, max(used, k + 1))
                colours[k] ^= 1 << j
        return total

    return extend(0, 1), targets


def strands(adj, exterior, x):
    """An edge is the mask of its endpoints. Consecutive edges share a face."""
    graph = {}
    for i in vertices(exterior & x):
        for j in vertices(exterior & ~x & adj[i]):
            e = (1 << i) | (1 << j)
            graph[e] = {(1 << k) | (1 << (j if x >> k & 1 else i))
                        for k in vertices(exterior & adj[i] & adj[j])}
    assert all(len(row) in (1, 2) and all(e in graph[f] for f in row)
               for e, row in graph.items())
    paths = []
    while graph:
        e = min(graph, key=lambda a: len(graph[a]))
        cycle = len(graph[e]) == 2
        path = []
        while e:
            path.append(e)
            e = next((f for f in graph.pop(e) if f in graph), None)
        assert not cycle or len(path) % 2 == 0
        paths.append(path)
    return sorted(paths, key=len)


def conflicts(paths, z):
    """A forced change of t on both parities of the same strand."""
    return tuple(len(p) for p in paths
                 if all(any((z & e) in (0, e) for e in p[j::2]) for j in (0, 1)))


def check_start(adj, exterior, x, y, targets, high):
    n = len(adj)
    all_v = (1 << n) - 1
    sizes, distinct, shared = switch_search(adj, exterior, x, y)
    paths = strands(adj, exterior, x)
    if n == 42:
        assert (sizes, distinct) == (([4, 4, 8, 8, 8, 16, 16, 32], 77)
                                     if high else ([8, 8, 16, 32], 57))
        assert not shared
        assert list(map(len, paths)) == ([7, 10, 47] if high else [18, 45])
    else:
        assert (sizes, distinct) == ([8, 8, 8, 16, 16, 32, 32, 32], 124)
        assert len(shared) == 6 and list(map(len, paths)) == [8, 10, 48]
        pair = mask("yI" if high else "zH")
        assert pair & exterior == pair
        assert all(adj[i].bit_count() == 5 and not adj[i] & ~exterior for i in vertices(pair))
        assert len(list(components(adj, pair))) == 1
    histogram = Counter()
    repairs = Counter()
    islands = Counter()
    for z in targets:
        key = conflicts(paths, z)
        histogram[key] += 1
        assert (not key) == (z in shared)
        d = x ^ z
        crossed = (d & x & adj[V]).bit_count()
        if crossed or not key:
            pieces = list(parts(adj, all_v, d))
            if crossed and len(pieces) == 2:
                repairs[key, crossed] += 1
            if not key:
                assert n == 43 and pair in pieces
                islands[crossed, len(pieces)] += 1
    assert shared <= targets
    both = sum(count for (_, k), count in repairs.items() if k == 2)
    if n == 42:
        assert (repairs.total(), both) == ((4427, 2076) if high else (4042, 1889))
        expected = {p for k in range(1, len(paths) + 1)
                    for p in combinations(map(len, paths), k)}
        assert set(histogram) == {p for p, k in repairs} == expected
    else:
        assert (repairs.total(), both) == (4349, 2077)
        assert islands == {(0, 3): 1, (0, 4): 1, (1, 3): 2, (1, 4): 2}
    assert not any(not p for p, k in repairs)
    print("high" if high else "low", sizes, distinct, len(shared), repairs.total(), both)
    for p in sorted(histogram, key=lambda p: (len(p), p)):
        print("  conflicts", p, histogram[p], repairs[p, 1] + repairs[p, 2])


def check_third(adj, exterior, x, y, targets):
    """One full cut works for both starts via the same two intermediate bits."""
    all_v = (1 << len(adj)) - 1
    z, u = bits("103320120201131032313020331120213201332002")
    t = 595669310065
    assert (z, u) == (247214209101, 2694342714012) and z in targets
    assert t & ~exterior == 0 and proper(adj, all_v, z, u)
    assert proper(adj, exterior, x ^ y, t) and proper(adj, exterior, t, z)
    for a, length in ((x, 45), (y, 47)):
        assert proper(adj, exterior, a, x ^ y)
        assert conflicts(strands(adj, exterior, a), z) == (length,)
        d = a ^ z
        assert not d & CENTRE and d & a & adj[V] == a & adj[V]
        assert len(list(parts(adj, all_v, d))) == 2
    paths = strands(adj, exterior, x ^ y)
    assert sorted(map(len, paths)) == [4, 8, 8, 18, 27]
    shared = {w for w in targets if not conflicts(paths, w)}
    assert len(shared) == 113 and shared == switch_search(adj, exterior, x ^ y, x)[2]
    print("third projection", len(shared), "shared targets, joint witness", z)


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for n in EXAMPLES:
        adj, exterior, x, y = instance(n)
        total, targets = projections(adj)
        assert (total, len(targets)) == {42: (28951, 27190), 43: (44786, 42265)}[n]
        print("order", n, "full colourings", total, "target cuts", len(targets))
        check_start(adj, exterior, x, y, targets, False)
        check_start(adj, exterior, y, x, targets, True)
        if n == 42:
            check_third(adj, exterior, x, y, targets)


if __name__ == "__main__":
    main()
