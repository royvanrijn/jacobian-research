#!/usr/bin/env python3
"""Binary graph certificates for HECKE_SHA_MULTIPLICITY.md. No arithmetic oracle.

Run with Python 3.10+ and assertions enabled. --exhaust also scans all the
small graphs described in the note, independently of the Pfaffian pruning.
Rows are integers with column zero at the low bit. Roots have indices 0,1.
"""

import argparse
from functools import reduce
from itertools import combinations, combinations_with_replacement, product
from operator import xor


def bits(x):
    while x:
        yield (x & -x).bit_length() - 1
        x &= x - 1


def pivots(rows):
    piv = {}
    for x in rows:
        while x:
            b = x & -x
            if b not in piv:
                piv[b] = x
                break
            x ^= piv[b]
    return piv


def rank(rows):
    return len(pivots(rows))


def null(matrix, support):
    piv = pivots(matrix[i] & support for i in bits(support))
    kernel = []
    for i in bits(support ^ sum(piv)):
        v = 1 << i
        for b in sorted(piv, reverse=True):
            if (v & piv[b]).bit_count() % 2:
                v |= b
        kernel.append(v)
    return kernel


def supports(labels, r):
    return [3 + sum(4 << i for i, t in enumerate(labels) if (t & x).bit_count() % 2)
            for x in range(1 << r)]


def alternating(rows):
    return all(not (x >> i & 1) and x == sum(1 << j for j, y in enumerate(rows)
                                            if y >> i & 1)
               for i, x in enumerate(rows))


def measure(matrix, masks):
    w = len(matrix)
    wedges = []
    for mask in masks:
        ker = null(matrix, mask)
        if len(ker) != 2:
            return None
        u, v = ker
        wedges.append(sum(v << (w*i) for i in bits(u)) ^
                      sum(u << (w*i) for i in bits(v)))
    omega = reduce(xor, wedges)
    top = rank((omega >> (w*i)) & ((1 << w)-1) for i in range(w))
    assert top % 2 == 0
    return top // 2, wedges


def bounds(labels, r):
    """Two analytic upper bounds on a, including the common-line case."""
    m = len(labels)
    t = rank(s ^ 3 for s in supports(labels, r) if s.bit_count() == 4)
    return min(max(1, m // 2), 1 << (r-t))


def verify(r, a, labels, matrix, flag, common=False):
    assert rank(labels) == r and min(labels) and max(labels) < 1 << r
    assert reduce(xor, labels) == 0
    assert len(matrix) == len(labels) + 2 and alternating(matrix)
    assert not (matrix[0] | matrix[1]) & 3
    got, wedges = measure(matrix, supports(labels, r))
    assert got == a <= bounds(labels, r)
    # Row i gives the i-th new coordinate of a character. The last
    # nonzero coordinate identifies the batch in the simultaneous lift.
    assert rank(flag) == len(flag) == r and max(flag) < 1 << r
    if common:
        # The second root vector lies in every plane. Distinct slots
        # of width w^2 encode the components of x tensor omega_x.
        assert matrix[1] == 0 and a == 1
        assert rank(wedges) < 1 << (r-1)
        width = len(matrix) ** 2
        wedges = [sum(z << (width*j) for j in bits(x))
                  for x, z in enumerate(wedges)]
    batches = [[] for _ in flag]
    for x in range(1, 1 << r):
        last = max(i for i, v in enumerate(flag) if (v & x).bit_count() % 2)
        batches[last].append(wedges[x])
    for i, batch in enumerate(batches):
        assert rank(batch) == len(batch) == 1 << i


# r, a, labels, hex rows including the two roots, lifting flag.
EXAMPLES = [
    (2, 1, "123", "18,0,10,1,5", (1, 2)),
    (2, 2, "11123", "20,4,2,40,0,1,8", (1, 2)),
    (2, 3, "112233", "94,78,1,2,3,2,2,1", (1, 2)),
    (2, 1, "1122", "28,0,10,1,24,11", (1, 2)),
    (2, 2, "111122", "58,8,80,3,1,80,1,24", (1, 2)),
    (2, 3, "11112222", "250,278,380,2,3,142,123,104,2e4,107", (1, 2)),
    (3, 1, "1247", "28,0,10,1,24,11", (4, 1, 3)),
    (3, 2, "112345", "4,34,3,20,2,4a,a0,40", (1, 2, 4)),
    (3, 3, "1234567", "104,114,3,60,2,8,88,140,83", (1, 2, 4)),
    (3, 4, "11224477", "170,16c,2,42,1,243,12b,0,243,120", (1, 2, 4)),
    (3, 5, "1122334455", "b44,764,3,710,748,2,d13,e00,45b,89b,1da,2c1", (1, 2, 4)),
    (3, 1, "112244", "ec,0,1,81,a0,91,1,39", (4, 1, 2)),
    (3, 2, "11112244", "c8,32c,2,3,180,2,101,111,d2,2", (4, 1, 2)),
    (3, 3, "1111222244", "104,7b8,1,2,cc2,d42,2b0,b52,8a3,cc2,232,3b0", (1, 2, 4)),
    (3, 4, "1111222244", "ca0,114,2,b80,202,1,400,c09,a0a,518,ac1,589", (1, 2, 4)),
    (3, 5, "111122224444", "2048,31a4,2,1,2dc0,1382,3e91,2172,28b2,2060,3050,2150,462,fd3", (1, 2, 4)),
    (3, 6, "111122224444", "16d4,1acc,3,2,3681,180,803,133,2ea0,3d13,2b11,2742,213,f10", (1, 2, 4)),
    (3, 7, "11112222444444", "d1d0,8cd0,c660,6c00,3,cac4,c4a7,a463,1,8824,d8ce,862a,c401,c088,346d,3ee7", (1, 2, 4)),
    (4, 1, '11224488', 'f4,200,3a9,274,349,30d,399,145,2f4,17e', (8, 4, 1, 2)),
    (4, 1, '1248f', 'c,0,1,11,68,50,30', (8, 4, 2, 1)),
    (4, 10, '11112222444488888888', '1b3ffc,3d2628,2281b9,1f3da7,56b85,1f8e4f,1e721,1751d,1272dd,2f4173,2f8eb,22a439,1aa589,181ddb,3007d0,391c64,882fb,c1f2d,2023a,13b22b,8f12b,ca06', (8, 4, 2, 1)),
    (4, 11, '1111222244444488888888', 'b92bb4,9230c4,8d7363,2833c0,4b6521,86955,d2112e,a0810b,f49cfd,10ec0d,bf9b10,338721,76854e,86823f,e90234,453f80,24cc15,ac3c52,73b504,c2443d,241f43,575d89,acd150,4a65c7', (8, 4, 2, 1)),
    (4, 12, '111122224444888888888888', '31be08,24aea74,3b7eeba,38c9e15,13c54e,3179786,24fbf12,145a624,de8670,9f71ef,2a9b1fd,127404f,2d7e669,33d16c7,2049a16,30655ff,3c03ef5,2c49b76,33afbec,254274a,18c3335,842c05,38b11c2,73170c,55a8ac,4ff46e', (8, 4, 2, 1)),
    (4, 13, '11112222444444448888888888', 'a9ab638,4d8eb18,536a640,d74c4c3,6995103,2e6df41,57e0c2c,4eca908,d9e9cb2,4aaf427,6c4d36d,94d81e2,ab0c731,d92c287,e38b63a,15c7faf,3740810,80c2365,ed38dec,c22cbd3,4a5f15f,f1952ec,58cea,b1437b3,4a1a94c,ca55431,b3c67de,6ae7909', (8, 4, 2, 1)),
    (4, 14, '1111222244444444888888888888', '1ea2117c,19508c98,8ed1eb1,1ffd9a03,1f864c67,33dd1795,2569d511,2bb0a726,6278ce1,396170ac,96139f6,610851e,1304466d,31d14680,3f593250,13a609ca,21a2676c,12758111,f4a913c,1ec4406c,3cc268aa,1ec387cd,1c3e666e,2c39a0bd,3e05f6fa,292ed9b9,39fc4959,27fc469f,57af23b,f9162e0', (8, 4, 2, 1)),
    (4, 15, '111122224444444444888888888888', 'dded3a8,4666d154,49f03872,2955ddf1,28dd1e0e,c274b44d,ac2e6f2e,2a4e4d09,560198cb,a0b34c51,28e4f2f8,d3b0e3dc,3547453f,13404c64,da593ecb,6d290d2b,50d6d318,d50912c3,f24114fb,eab2c0d1,ac094a3d,67c88e66,442574bf,ad290e15,6a2b80d,312c69a2,f9f29143,4498c4dd,66077900,56bc96d8,3c6fc926,49e4a60', (8, 4, 2, 1)),
    (4, 2, '1111224488', '2a8,2b4,dba,705,5a6,97,900,f37,edc,18b,99c,5c4', (8, 1, 4, 2)),
    (4, 2, '111248f', 'c,1c4,12b,c5,0,44,12a,a,46', (4, 2, 1, 12)),
    (4, 3, '111122224488', '1c10,160,1be0,690,2829,3d96,1f06,322c,2c66,3ccc,3369,375,26e5,17b0', (1, 8, 2, 5)),
    (4, 3, '1122348f', '20,338,280,f2,3aa,21b,8,21c,12,b6', (8, 2, 1, 4)),
    (4, 4, '111122224488', '77c,1610,21e1,c21,f63,241d,2a95,744,3295,11d3,30bb,1058,f02,564', (1, 8, 5, 2)),
    (4, 4, '12478bde', '140,10,288,64,62,58,3b9,244,241,1c4', (8, 4, 2, 1)),
    (4, 5, '11112222444488', '596c,6fa4,276b,f445,9e40,61c7,1ebd,9262,227,7dd6,225e,d253,ead9,562e,3a2b,1898', (8, 4, 2, 1)),
    (4, 5, '11224488ff', '4c8,fa0,80,c11,868,b52,cb1,947,aa2,122,84b,5fa', (8, 4, 2, 1)),
    (4, 6, '111112478bde', '2ad4,3244,b3,1c80,85,3404,883,1f5d,880,1483,2a8,31c9,2aaa,1823', (8, 4, 2, 1)),
    (4, 6, '11112222444488', '4cbc,2c78,8601,c9d3,e66b,f253,fbba,149,e4c8,8074,b117,d04b,ec60,d572,3979,3f7c', (1, 8, 4, 2)),
    (4, 7, '111112224488de', '27d0,1c0,d020,4570,80a9,379c,d68b,a573,e8ab,4861,20e9,2300,64,da1,834c,41d4', (8, 4, 2, 1)),
    (4, 7, '1111222244448888', '2f698,39b6c,27ca,25317,25729,1cc12,1b106,11b05,64de,309f,24135,150a2,3cadb,1c345,13d39,3063,78e2,141b', (1, 2, 4, 8)),
    (4, 8, '1111222244448888', '2f698,39b6c,27ca,25317,25729,14c12,1b106,11b05,64de,709f,24135,150a2,3cadb,1c345,13f39,3043,78e2,141b', (8, 4, 2, 1)),
    (4, 9, '111122224444888888', '38e58,df348,d71c0,16e43,d961,5f650,dbabf,4ab44,7d896,7d8eb,c1829,ea7d9,fe776,bd8ee,9b33e,97bf3,6f36f,13b01,91fe6,4fc46', (8, 4, 2, 1)),
]


def transpose(cols, height):
    return [sum(1 << j for j, c in enumerate(cols) if c >> i & 1)
            for i in range(height)]


def symplectic_columns(rows):
    # Peel off a hyperbolic plane each time.
    rows = list(rows)
    while any(rows):
        i = next(i for i, v in enumerate(rows) if v)
        j = next(bits(rows[i]))
        u, v = rows[i], rows[j]
        yield u
        yield v
        rows = [z ^ (v if u >> k & 1 else 0) ^ (u if v >> k & 1 else 0)
                for k, z in enumerate(rows)]


def extend(old, cols):
    d = len(old)
    return ([x | (y << d) for x, y in zip(old, transpose(cols, d))] +
            [c | (1 << (d + (j ^ 1))) for j, c in enumerate(cols)])


def join(left, right):
    # Relabel roots together, keeping each copy's other vertices in order.
    first = [(m & 1) | ((m & ~1) << 1) for m in left]
    second = [((m & 1) << 1) | ((m & ~1) << len(left)) for m in right]
    return [first[0], second[0]] + first[1:] + second[1:]


def partial(a, cache):
    """One-root kernel vectors spanning exactly a dimensions."""
    k = 1 << (a.bit_length()-1)
    g, ls = cache[k]
    if k == a:
        return g, ls
    if k == 2:
        return extend(g, [1, 0]), ls + [2, 2]
    u = a-k
    h = len(g) - k//2
    mask = (1 << h)-1
    cols = [v & mask for v in g[h:]]
    # C acts by blocks of order three, one optional shear, then identities.
    q = u//2
    for i in range(0, len(cols), 2):
        if q >= 2:
            cols[i], cols[i+1] = cols[i+1], cols[i] ^ cols[i+1]
            q -= 2
        elif q == 1:
            cols[i] ^= cols[i+1]
            q -= 1
    assert q == 0
    gc = extend([v & mask for v in g[:h]], cols)
    aux = list(symplectic_columns([x ^ y for x, y in zip(g, gc)]))
    if u % 2:
        eligible = cols + [1 << j for j in range(h, len(g))]
        extra = next(v for v in eligible if rank(aux + [v]) > len(aux))
        aux.extend([extra, 0])
    return extend(g, aux), ls + [k]*len(aux)



def recursive(limit):
    cache = {1: ([0], [])}
    one, other, labels = [2, 1, 0], [4, 0, 1], [1, 1]
    for r in range(1, limit+1):
        n = 1 << r
        delta = [x ^ y for x, y in zip(one, other)]
        assert rank(delta) == n
        for graph in one, other:
            assert alternating(graph)
            vectors = []
            for s in supports(labels, r):
                v, = null(graph, s >> 1)
                vectors.append(v)
            assert rank(vectors + null(delta, (1 << (n+1))-1)) == n+1
        cache[n] = (one, labels.copy())
        for a in range(1, n+1):
            right, ls = partial(a, cache)
            assert len(ls) == (0 if a == 1 else a + a%2)
            verify(r, a, labels + ls, join(one, right), [1 << i for i in range(r)])
        p = list(symplectic_columns(delta))
        ps = [p[i+1] if i % 2 == 0 else p[i-1] ^ p[i] for i in range(n)]
        one, other = extend(one, p), extend(other, ps)
        labels += [n] * n


def label_types(r, m):
    # Remove vertex reorderings and changes of character basis.
    group = []
    for basis in product(range(1, 1 << r), repeat=r):
        if rank(basis) == r:
            group.append([reduce(xor, (basis[j] for j in bits(x)), 0)
                          for x in range(1 << r)])
    seen = set()
    for ls in combinations_with_replacement(range(1, 1 << r), m):
        if reduce(xor, ls) or rank(ls) < r or ls in seen:
            continue
        yield ls
        for action in group:
            seen.add(tuple(sorted(action[j] for j in ls)))


def scan(r, m):
    # Independent exhaustive scan for a>1. A graph with root rank <2
    # cannot give this. Normalise two pivot columns, then shear the roots.
    maximum = count = 0
    for ls in label_types(r, m):
        masks = supports(ls, r)
        for b in product(range(4), repeat=m):
            i = next((h for h, z in enumerate(b) if z), None)
            if i is None or b[i] != 1:
                continue
            j = next((h for h, z in enumerate(b) if z >= 2), None)
            if j is None or b[j] != 2:
                continue
            free = [h+2 for h in range(m) if h not in (i, j)]
            edges = list(combinations(free, 2))
            base = [x << 2 for x in transpose(b, 2)] + list(b)
            for w in range(1 << len(edges)):
                mat = base.copy()
                for h in bits(w):
                    u, v = edges[h]
                    mat[u] |= 1 << v
                    mat[v] |= 1 << u
                count += 1
                result = measure(mat, masks)
                if result:
                    a, _ = result
                    assert a <= bounds(ls, r)
                    maximum = max(maximum, a)
    print(f"r={r}, m={m}: {count} normal forms, max a (root rank 2)={maximum}")
    return maximum


def minimum_bound(r, a, separate):
    d = (a-1).bit_length()
    if separate:
        return max(2*r+2*d, 2*a, (a+2*r+1)//2*2 if a>1 else 0)
    h = 1
    while d+h > 1 << (h-1):
        h += 1
    return max(r+h, 2*a if a >= 2 else 0)


# Partners for the degree-sixteen seeds, keyed by a.
PARTNERS = {
    10: "10b150,26e7d8,a4000,14d772,17a1eb,47558,10283b,1baf12,4f6bb,36758a,1f9baa,1de4c0,70729,168bf3,48b2e,3c6d9b,101c90,c3696,2aff3a,368c84,29aed9,1c8202",
    11: "89abc4,387f54,d1da13,35f000,de6b06,a87e40,611023,56ca01,9c3c13,c1b0b7,198922,23c5b7,51e36e,c0d33b,bcb8be,f47e8d,c61e4d,6d0890,53c198,e24533,24d59e,1ac86a,fb2d4,9e335",
    12: "1c2b6b8,9d785c,baf432,22171a3,23d1f87,2aabc0d,39e1882,34bdf59,2a25698,1173591,858bb5,31224f2,10863ff,306da2f,349318e,7c24a5,3c4469a,2402be5,289a652,394d0f6,2288a56,1d0813c,2a3c081,36d0567,a97ac1,df69f8",
    13: "ac1bed8,7f86d08,479f798,7fd23f7,213376d,a9ab498,d958199,d297b6d,a74e4de,c5c749d,f6c2b37,df50483,a2b82b5,49dc7bf,a7ea386,4387165,90438dd,ec45030,c36f48,b80f6ae,500eb7e,340dd8e,3264f0f,60e286b,4790cca,cea553b,b92aece,60b5fe1",
    14: "27c87274,1c9ea4cc,3fadb9f3,5e6e0b2,8eb98cd,1ca1460d,2feacd97,4e0de5e,35678e44,3743fda1,2f6c5be2,84197d4,34e70e95,20a1820f,4e886e9,3b406bde,25523b34,345d135a,3a2150e,23924457,25cb0002,294475fc,2db3dfd9,1a5c70ff,3c7d874d,388c8645,195357ef,7e08c76,27829326,137bb745",
    15: "7a81e1ec,5672a938,141cb0c9,711ca3b7,a1a8eea,3bd49c1b,15246615,804c131d,58426a8b,e7b2bdd8,f6bd8a70,79cc4732,2fb462a4,bf4f534f,cc52b941,b789463f,9566a401,8a5d6312,cf1b3cec,3326ac9c,1ba6563e,f3591642,e8a369a2,3d509e21,5abdba68,753eb633,a285f646,71d67931,2bb9ad6f,9ee8be29,b644f0b,2467e680",
    8: "254dc,1f3bc,13203,c5c3,36d83,12a42,39029,34c1b,1b81a,24426,a299,301b0,18147,34536,3229b,154a,279f6,16ad1",
    9: "30ef0,2bcd4,5c71a,926e4,be207,330c9,3022b,6a62b,3ba04,fc1dd,7688f,19503,42922,655ba,2a614,24b96,40f7d,4e7f3,b3684,40218",
}


def validate_seeds():
    assert sorted(PARTNERS) == list(range(8, 16))
    for a, raw in PARTNERS.items():
        [(s, rows)] = [(s, rows) for r, b, s, rows, flag in EXAMPLES
                       if r == 4 and b == a and len(s) == 2*a and len(set(s)) == 4]
        ls = [int(x, 16) for x in s]
        graphs = [[int(x, 16) for x in row.split(",")] for row in (rows, raw)]
        for r in range(4, 6):
            w = len(ls) + 2
            masks = supports(ls, r)
            delta = [x ^ y for x, y in zip(*graphs)]
            radical = null(delta, (1 << w)-1)
            assert len(radical) == 2
            for g in graphs:
                assert alternating(g) and (g[0] | g[1]) & 3 == 0
                t, wedges = measure(g, masks)
                assert t * 2 == w - 2 and rank(wedges) == 1 << r
                span = [x for s in masks for x in null(g, s)]
                assert rank(span) == w-2 and rank(span + radical) == w
            p = list(symplectic_columns(delta))
            ps = [p[i+1] if i % 2 == 0 else p[i-1] ^ p[i] for i in range(len(p))]
            graphs = [extend(graphs[0], p), extend(graphs[1], ps)]
            ls += [1 << r] * len(ls)
    print("All eight intermediate seeds and their first doublings checked")



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exhaust", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    verify(5, 1, [1, 2, 4, 8, 16, 31], [28, 0, 1, 81, 41, 208, 168, 96],
           (16, 8, 4, 1, 3), common=True)
    assert minimum_bound(5, 1, False) == 6
    print("Degree 32: one pair with six primes via the common line")
    validate_seeds()
    recursive(6)
    print("All intermediate multiplicities and maximum checked through degree 64")
    for r in (2, 3, 4):
        n = 1 << r
        costs = {(s, n): 2*n for s in (False, True)}
        for rr, a, text, rows, flag in EXAMPLES:
            if rr != r:
                continue
            ls = [int(x, 16) for x in text]
            verify(r, a, ls, [int(x, 16) for x in rows.split(",")], flag, common=(text == "1248f"))
            for s in (False, True):
                if not s or len(set(ls)) == r:
                    costs[s, a] = min(len(ls), costs.get((s, a), len(ls)))
        for s in (False, True):
            values = [costs[s, a] for a in range(1, n+1)]
            expected = [minimum_bound(r, a, s) for a in range(1, n+1)]
            assert values == expected
            print(n, "separate" if s else "shared allowed", values)
        if args.exhaust and r <= 3:
            for m in range(r+1, 7):
                maximum = scan(r, m)
                assert max(1, maximum) == max(a for a in range(1, n+1)
                                              if costs[False, a] <= m)


if __name__ == "__main__":
    main()
