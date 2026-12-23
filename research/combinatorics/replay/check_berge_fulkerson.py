"""Berge--Fulkerson counts and marked transfers. Python 3, PARI/GP.

Default includes the 431 Petersen twist. Use --graphs-only for the
finite graph certificates without PARI. Vertices, slots and bits start at 0.
"""
import argparse
from collections import Counter
from itertools import combinations, product
from math import factorial

from check_cycle_covers import (CUBE, PETERSEN, TET, columns, cycles, rank, ranks,
                                read_graph, selmer_dimension)
from check_selmer_cuts import alternating, cut, kernel, span

TRIPLES = [sum(1 << i for i in t) for t in combinations(range(6), 3)]
SPLITS = [t for t in TRIPLES if t & 1]
ALL = (1 << len(SPLITS))-1


def bits(x):
    return [i for i in range(x.bit_length()) if x >> i & 1]


def stars(n, edges):
    return [cut(edges, 1 << v) for v in range(n)]


def matchings(n, edges):
    inc = stars(n, edges)
    return [u for u in range(1 << len(edges)) if u.bit_count() == n//2
            and all((u & v).bit_count() == 1 for v in inc)]


def ordered(words, m, target):
    """Split six slots into triples. Use base four, so triple sums have no carries."""
    enc = [sum(1 << (2*i) for i in bits(x)) for x in words]
    sums = Counter(a+b+c for a, b, c in product(enc, repeat=3))
    # For target two discard 3, for target four discard 0.
    even = (4**m-1)//3
    def allowed(z):
        if target == 2:
            return z & (z >> 1) & even == 0
        return (z | (z >> 1)) & even == even
    return sum(k*sums[target*even-z] for z, k in sums.items() if allowed(z))


def from_dimensions(rows, m):
    sizes = [4**(len(rows)-r) for r in ranks(rows, m)]
    for i in range(m):
        bit = 1 << i
        for j in range(1 << m):
            if j & bit:
                sizes[j] = min(sizes[j], sizes[j ^ bit])
    for i in range(m):
        bit = 1 << i
        for j in range(1 << m):
            if not j & bit:
                sizes[j] -= sizes[j | bit]
    return {j: k for j, k in enumerate(sizes) if k}


def counts(n, edges):
    m = len(edges)
    rows = cycles(n, edges)
    words = span(rows)
    full = (1 << m)-1
    f = from_dimensions(rows, m)
    assert f == Counter(full ^ (a | b) for a in words for b in words)
    bf = six = 0
    for s, w in f.items():
        for t, z in f.items():
            if s & t:
                continue
            if s ^ t in words:
                bf += w*z
            if s ^ t ^ full in words:
                six += w*z
    assert bf == ordered(words, m, 4) == ordered(matchings(n, edges), m, 2)
    assert six == ordered(words, m, 2)
    return bf, six


def labels(ms, m):
    return tuple(columns(ms, m))


def check_cover(n, edges, lab):
    assert len(lab) == len(edges) and all(x.bit_count() == 2 for x in lab)
    for star in stars(n, edges):
        x, y, z = (lab[i] for i in bits(star))
        assert x | y | z == 63


def passing(n, edges, lab):
    """An edge belongs to R when its label straddles the partition."""
    result = 0
    for i, t in enumerate(SPLITS):
        sets = list(range(n))
        parity = [0]*n
        for (u, v), p in zip(edges, lab):
            if (t & p).bit_count() == 1:
                if sets[u] != sets[v]:
                    a, b = sets[u], sets[v]
                    sets = [a if x == b else x for x in sets]
            elif t & p == p:
                parity[u] ^= 1
                parity[v] ^= 1
        if not any(sum(parity[j] for j in range(n) if sets[j] == x) & 1 for x in set(sets)):
            result |= 1 << i
    return result


def all_directions(n, edges, lab):
    """Test all 20 full three-spaces in the six-row span in seven directions."""
    rows = cycles(n, edges)
    mask = (1 << len(edges))-1
    A = columns([63 ^ x for x in lab], 6)
    assert set(lab) == {2**i+2**j for i, j in combinations(range(6), 2)}
    assert rank(A) == 5
    ok = passing(n, edges, lab)
    for t in TRIPLES:
        a, b, z = (A[i] for i in bits(t))
        direct = a ^ b ^ z
        U = sorted(span([a, b, z]))
        assert len(U) == 8
        good = []
        for c in U[1:]:
            x = next(w for w in U if w not in (0, c))
            y = next(w for w in U if w not in (0, c, x, x ^ c))
            rhs = mask ^ (x | y)
            restricted = [c & w for w in rows]
            if rank(restricted) == rank(restricted + [rhs]):
                good.append(c)
        idx = SPLITS.index(t if t & 1 else 63 ^ t)
        assert good == ([direct] if ok >> idx & 1 else [])
    return ok


P_LAB = labels(sorted(matchings(10, PETERSEN), key=bits), 15)
assert len(matchings(10, PETERSEN)) == 6
# Each Petersen edge gives a different pair. Multiplicities add to two
# for every pair, forcing one use of every perfect matching.
check_cover(10, PETERSEN, P_LAB)


def cube_lifts(port):
    """At cube vertex 0 prescribe the pairs on edges to 1,2,4, in that order."""
    assert CUBE[:3] == [(0, 1), (0, 2), (0, 4)]
    ms = matchings(8, CUBE)
    choices = [[m for m in ms if port[(m & 7).bit_length()-1] >> i & 1] for i in range(6)]
    assert [len(x) for x in choices] == [3]*6
    for choice in product(*choices):
        lab = labels(choice, 12)
        if all(x.bit_count() == 2 for x in lab):
            check_cover(8, CUBE, lab)
            assert lab[:3] == port
            yield lab


def incidence():
    local = Counter(ALL ^ passing(8, CUBE, lab) for lab in cube_lifts((3, 12, 48)))
    print("cube failure masks", sorted(local.items()))
    assert sum(local.values()) == 48
    assert local == {0: 40, **{m: 1 for m in (54, 90, 149, 281, 553, 581, 650, 774)}}
    coeff = Counter()
    for subset in range(1, ALL+1):
        ways = sum(v for s, v in local.items() if not subset & s)
        coeff[ways] += (-1)**(1+subset.bit_count())
    assert {k: v for k, v in coeff.items() if v} == {46: 4, 43: -24, 42: 40, 41: -24, 40: 5}


def double_cube():
    # Keep the original vertex labels except at 0 and 2. Cube vertex j > 0
    # maps to 10+j and 17+j respectively. Renumber vertices consecutively.
    base = [(u, v) for u, v in PETERSEN if u not in (0, 2) and v not in (0, 2)]
    const = tuple(p for (u, v), p in zip(PETERSEN, P_LAB) if (u, v) in base)
    local = []
    for r, v in enumerate([0, 2]):
        offset = 10 + 7*r
        nbrs = sorted((x ^ y ^ v, p) for (x, y), p in zip(PETERSEN, P_LAB) if v in (x, y))
        arms = dict(zip([1, 2, 4], (w for w, _ in nbrs)))
        base.extend((offset+x if x else arms[y], offset+y) for x, y in CUBE)
        local.append(list(cube_lifts(tuple(p for _, p in nbrs))))
    relabel = {v: i for i, v in enumerate(sorted(set(sum(base, ()))))}
    edges = [(relabel[u], relabel[v]) for u, v in base]
    assert len(relabel) == 22 and len(set(tuple(sorted(e)) for e in edges)) == len(edges) == 33
    hist = Counter()
    for left, right in product(*local):
        lab = const + left + right
        check_cover(22, edges, lab)
        k = passing(22, edges, lab).bit_count()
        if not hist[k] and k in (0, 10):
            assert all_directions(22, edges, lab).bit_count() == k
            print("22 vertices", k, "successful splits, cube labels", left, right)
        hist[k] += 1
    print("22 vertices histogram", sorted(hist.items()))
    assert [hist[k] for k in range(11)] == [4, 19, 119, 193, 125, 448, 336, 228, 576, 0, 256]


def families():
    """Compare local intersection with a fresh global test on G_1 and G_2."""
    for r in (1, 2):
        g = [(x, y, p) for (x, y), p in zip(PETERSEN, P_LAB)]
        def triangle(v, n):
            star = sorted((x ^ y ^ v, p) for x, y, p in g if v in (x, y))
            g[:] = [(x, y, p) for x, y, p in g if v not in (x, y)]
            ns = (v, n, n+1)
            for i, (other, p) in enumerate(star):
                g.append((ns[i], other, p))
                g.append((ns[(i+1) % 3], ns[(i+2) % 3], p))
        n = 10
        for _ in range(r):
            triangle(0, n)
            n += 2
        marked = []
        for v in range(10, 10+r):
            triangle(v, n)
            # Both new internal neighbours have larger numbers than the external one.
            new = [x ^ y ^ v for x, y, _ in g if v in (x, y) and x ^ y ^ v < n]
            assert len(new) == 1
            triangle(v, n+2)
            marked.append(n+2)
            n += 4
        pieces = []
        for v in marked:
            star = sorted((x ^ y ^ v, p) for x, y, p in g if v in (x, y))
            g = [(x, y, p) for x, y, p in g if v not in (x, y)]
            arm = dict(zip([1, 2, 4], (x for x, _ in star)))
            nb = [None, v, n, n+1, n+2, n+3, n+4, n+5]
            patch = [(nb[x] if x else arm[y], nb[y]) for x, y in CUBE]
            pieces.append([(list(zip(patch, lab)), passing(8, CUBE, lab))
                           for lab in cube_lifts(tuple(p for _, p in star))])
            n += 6
        assert n == 10 + 12*r
        checked = 0
        for patches in product(*pieces):
            target = ALL
            final = g.copy()
            for patch, local in patches:
                final.extend((x, y, p) for (x, y), p in patch)
                target &= local
            edges = [(x, y) for x, y, _ in final]
            labels_here = [p for _, _, p in final]
            check_cover(n, edges, labels_here)
            assert target == passing(n, edges, labels_here)
            checked += 1
        assert checked == 48**r
        print("assembled graph", r, "global masks checked", checked)


def graph_controls():
    for name, n, edges, expected in (
            ("K4", 4, TET, (90, 480)),
            ("K3,3", 6, [(i, j) for i in range(3) for j in range(3, 6)], (900, 2400)),
            ("cube", 8, CUBE, (4320, 13440)), ("Petersen", 10, PETERSEN, (720, 37440))):
        assert counts(n, edges) == expected
        print(name, "ordered BF, six double covers", expected)
    assert all_directions(10, PETERSEN, P_LAB) == ALL
    incidence()
    double_cube()
    families()


def arithmetic():
    adj = alternating(stars(10, PETERSEN)[:-1], 15)
    primes, readings = read_graph(adj,
        [73, 79, 239, 419, 2017, 2843, 3797, 63241, 89989,
         192173, 251677, 463319, 2314673, 3802961, 4345769, 5147369])
    C = span(kernel(readings, 16))
    assert C == span(cycles(10, PETERSEN)) and selmer_dimension(primes) == 6
    assert ordered(C, 15, 4) == factorial(6)
    A = columns([63 ^ x for x in P_LAB], 6)
    assert A == [29178, 8054, 26581, 15085, 20395, 31775] and set(A) <= C
    t = A[0] ^ A[1] ^ A[2]
    a, b = A[0] ^ t, A[1] ^ t
    ds = [x for x in C if (x & t) == 32767 ^ (a | b)]
    assert ds == [25462]
    d, = ds
    five = [a ^ t ^ d, a ^ b ^ t ^ d, b ^ t ^ d, t, d]
    assert set(five) <= C and all(x.bit_count() == 2 for x in columns(five, 15))
    print("Petersen, six supports", A, "additional class", ds, "five supports", five)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--graphs-only", action="store_true")
    args = parser.parse_args()
    graph_controls()
    if not args.graphs_only:
        arithmetic()
