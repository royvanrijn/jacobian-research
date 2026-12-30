"""Independent loop and matching expansion of the rank-four comparison. Python 3.12."""

from collections import Counter
from itertools import combinations, product

from check_pairing_colours import bipyramid, dual, ico, petersen, rank, report


def sphere14():
    # A triangulation of order 14, with the cyclic links stored in vertex order.
    words = "bcdef,afghc,abhid,acije,adjkf,aeklgb,bflmh,bgmic,chmnjd,dinke,ejnlf,fknmg,glnih,imlkj"
    faces = Counter()
    for i, word in enumerate(words.split(",")):
        ring = [ord(c)-97 for c in word]
        for j, k in zip(ring, ring[1:]+ring[:1]):
            faces[tuple(sorted((i, j, k)))] += 1
    assert len(faces) == 24 and set(faces.values()) == {3}
    edges = Counter(e for f in faces for e in combinations(f, 2))
    assert len(edges) == 36 and set(edges.values()) == {2}
    assert len(components(14, edges)) == 1
    for v in range(14):
        link = [tuple(x for x in f if x != v) for f in faces if v in f]
        assert max(map(len, components(14, link))) == len(link)
    return sorted(faces)


def components(n, edges):
    """Vertex sets of components, keeping isolated vertices."""
    sets = [{i} for i in range(n)]
    for i, j in edges:
        if sets[i] is not sets[j]:
            merged = sets[i] | sets[j]
            for v in merged:
                sets[v] = merged
    return [s for i, s in enumerate(sets) if i == min(s)]


def difference_count(k, edges):
    """Use each unlabelled partition once, including splits with three parts."""
    counts = [0]*4
    for p in product(range(3), repeat=k):
        if p[0] != 0 or 1 not in p or (2 in p and p.index(1) > p.index(2)):
            continue
        r = 1+max(p)
        mono = [(i, j) for i, j in edges if p[i] == p[j]]
        parts = components(k, mono)
        beta = len(mono)-k+len(parts)
        for part in parts:
            boundary = Counter(p[j if i in part else i] for i, j in edges
                               if (i in part) != (j in part))
            if any(d % 2 for d in boundary.values()):
                assert r == 3
                break
        else:
            counts[r] += (1 << (2*k-3+beta)) - ((1 << (k-1)) if r == 2 else 0)
    return counts[2:]


def loops(n, faces):
    stars = dual(faces)
    m = 3*n-6
    edges = [tuple(i for i, s in enumerate(stars) if e in s) for e in range(m)]
    assert len(stars) == 2*n-4 and all(len(e) == 2 for e in edges)
    # Reconstruct the primal edges in the order used in dual().
    primal = list(dict.fromkeys(e for f in faces for e in combinations(sorted(f), 2)))
    assert len(primal) == m
    all_edges = (1 << m)-1
    even = Counter()
    factors = {}
    j2 = [0, 0]
    for x in range(1 << (n-1)):
        mask = sum((((x >> u) ^ (x >> v)) & 1) << i for i, (u, v) in enumerate(primal))
        selected = [e for i, e in enumerate(edges) if mask >> i & 1]
        assert all(sum(mask >> i & 1 for i in star) in (0, 2) for star in stars)
        parts = components(len(stars), selected)
        k = sum(len(c) > 1 for c in parts)
        even[k] += 1
        if not all(len(c) % 2 == 0 for c in parts):
            continue
        idx = {i: j for j, c in enumerate(parts) for i in c}
        contracted = [(idx[u], idx[v]) for i, (u, v) in enumerate(edges) if not mask >> i & 1]
        assert len(contracted) == n-2 and len(parts) == k
        factors[all_edges ^ mask] = k
        values = difference_count(k, contracted)
        for j in range(2):
            j2[j] += values[j]
    assert even[0] == 1
    N = sum((3**k-3)//6*v for k, v in even.items() if k)
    # Three disjoint perfect matchings give an unlabelled Tait colouring.
    profile = Counter()
    for i, j, l in combinations(factors, 3):
        if i | j | l == all_edges:
            profile[tuple(sorted((factors[i], factors[j], factors[l])))] += 1
    assert 3*sum(profile.values()) == sum(1 << (k-1) for k in factors.values())
    tangent = kempe = 0
    for ks, count in profile.items():
        tangent += ((1 << (sum(ks)-3))-1)*count
        kempe += sum((1 << (k-1))-1 for k in ks)*count
    t = sum(profile.values())
    return N, t, tangent, kempe, *j2


def incidences(stars):
    """Enumerate all binary forms, without assuming the graph is plane."""
    m = 3*len(stars)//2
    # Eliminate star relations in the edge presentation of the dual cycle space.
    pivots = {}
    for triple in stars:
        row = sum(1 << i for i in triple)
        while row:
            j = row.bit_length()-1
            if j not in pivots:
                pivots[j] = row
                break
            row ^= pivots[j]
    labels = []
    b = 0
    for i in range(m):
        if i not in pivots:
            labels.append(1 << b)
            b += 1
        else:
            x = 0
            for j in range(i):
                if pivots[i] >> j & 1:
                    x ^= labels[j]
            labels.append(x)
    assert b == len(stars)//2+1
    assert all(labels[i] ^ labels[j] ^ labels[k] == 0 for i, j, k in stars)
    pairs = list(combinations(range(b), 2))

    def test(x, y):
        return sum(((((x >> i) & (y >> j)) ^ ((x >> j) & (y >> i))) & 1) << l
                   for l, (i, j) in enumerate(pairs))

    tests = [test(labels[i], labels[j]) for i, j, _ in stars]
    rows = [0]*b
    homogeneous, tait, full = {}, {}, {}
    for i in range(1, 1 << len(pairs)):
        mask = i ^ (i >> 1)
        u, v = pairs[(i & -i).bit_length()-1]
        rows[u] ^= 1 << v
        rows[v] ^= 1 << u
        bit = (tests[0] & mask).bit_count() % 2
        if not all((r & mask).bit_count() % 2 == bit for r in tests):
            continue
        r = rank(rows)
        if r == 2:
            (tait if bit else homogeneous)[mask] = tuple(rows)
        elif r == 4 and bit:
            full[mask] = tuple(rows)

    z = Counter()
    for d, plane in homogeneous.items():
        n = sum(rank(plane+space) == 4 for space in full.values())
        meet = sum(rank(plane+other) < 4 for other in tait.values())
        j = sum(f ^ d in full and rank(space+full[f ^ d]) == 4
                for f, space in full.items())
        assert n == len(tait)-meet+j and (not n or tait)
        if any(all((r & labels[e]).bit_count() % 2 == 0 for r in plane for e in triple)
               for triple in stars):
            assert n == len(tait)
        z[n] += 1
    print("planes", len(tait), dict(z))
    return len(tait), dict(z)


def check(n, faces):
    N, t, tangent, kempe, two, three = loops(n, faces)
    expected = {
        6: (3, 4, 10, 6, 0, 0, 10, 10),
        7: (11, 5, 15, 10, 10, 0, 62, 17),
        8: (39, 12, 102, 44, 126, 16, 650, 82),
        9: (127, 21, 315, 112, 784, 112, 3794, 273),
        12: (1047, 10, 0, 0, 0, 0, 10472, 12),
        14: (5903, 20, 106, 66, 3622, 8, 121670, 92),
    }
    total, L, j2, j4, p60, t_direct = report(n, faces)
    assert (N, t, tangent, kempe, two, three, L, p60) == expected[n]
    print(n, expected[n], "rank-four solutions", total, flush=True)
    assert t == t_direct and two+three == j2
    assert p60 == j4+t+kempe
    assert L-j2-j4 == N*t+tangent-2*kempe
    assert L-p60 == (N-1)*t+tangent-3*kempe+j2
    assert L-p60 >= (N-4)*t
    if n in (12, 14):
        assert L-p60 >= (N-1)*t+tangent


if __name__ == "__main__":
    assert __debug__, "Run without -O"
    assert incidences(dual(bipyramid(4))) == (4, {2: 3})
    assert incidences(dual(bipyramid(5))) == (5, {5: 11})
    assert incidences(petersen()) == (0, {0: 6})
    for n in range(6, 10):
        check(n, bipyramid(n-2))
    check(12, ico())
    check(14, sphere14())
