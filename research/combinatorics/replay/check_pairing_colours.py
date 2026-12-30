"""Exact binary pairing and direct cubic star counts. CPython 3.12, standard library."""

from collections import Counter
from itertools import combinations


def rank(rows):
    basis = {}
    for v in rows:
        while v:
            i = v.bit_length()
            if i not in basis:
                basis[i] = v
                break
            v ^= basis[i]
    return len(basis)


def matrix(m):
    a = [0]*4
    for k, (i, j) in enumerate(combinations(range(4), 2)):
        if m >> k & 1:
            a[i] |= 1 << j
            a[j] |= 1 << i
    return a


def wedge(x, y):
    return sum((((x >> i & y >> j) ^ (x >> j & y >> i)) & 1) << k
               for k, (i, j) in enumerate(combinations(range(4), 2)))


def elems(mask):
    while mask:
        yield (mask & -mask).bit_length()-1
        mask &= mask-1


V = range(16)
R = [rank(matrix(m)) for m in range(64)]
M4 = sum(1 << m for m, r in enumerate(R) if r == 4)
M2 = sum(1 << m for m, r in enumerate(R) if r == 2)
TEST = [[sum(1 << m for m in range(64) if (m & wedge(x, y)).bit_count() % 2)
         for y in V] for x in V]
STD = 1+32


def stats(n, faces):
    # Fix a hyperbolic pair on the first face, then finish the most faces first.
    order = list(faces[0])
    while len(order) < n:
        v = max(sorted(set(range(n))-set(order)), key=lambda i:
                sum(1 for f in faces if i in f and set(f)-{i} <= set(order)))
        order.append(v)
    check = [[] for _ in order]
    for f in faces:
        i, j, k = sorted(map(order.index, f))
        check[k].append((i, j))
    hist = Counter()

    x = [0, 1, 2]+[0]*(n-3)

    def visit(k, d, mask):
        if k == n:
            if d != 4:
                return
            p = list(elems(mask & M4))
            t = (len(p), (mask & M2).bit_count(),
                 sum(R[a ^ b] == 2 for a, b in combinations(p, 2)))
            assert mask.bit_count() == sum(t[:2]) and STD in p
            hist[t] += 1
            return
        # The first new vectors in the orthogonal plane have bits 4 then 8.
        for z in range({2: 8, 3: 12, 4: 16}[d]):
            w = mask
            for i, j in check[k]:
                w &= TEST[x[i] ^ z][x[j] ^ z]
                if not w >> STD & 1:
                    break
            else:
                x[k] = z
                visit(k+1, d+int(z >= 1 << d), w)
    visit(3, 2, TEST[1][2])
    return hist


def bipyramid(k):
    return [(i, (i+1) % k, j) for i in range(k) for j in (k, k+1)]


def ico():
    return [t for i in range(5) for j in [(i+1) % 5] for t in
            [(i, j, 10), (i+5, j+5, 11), (i, j, i+5), (i+5, j+5, j)]]


def dual(faces):
    labels = {}
    stars = []
    for f in faces:
        star = []
        for e in combinations(sorted(f), 2):
            star.append(labels.setdefault(e, len(labels)))
        stars.append(tuple(star))
    assert set(Counter(i for star in stars for i in star).values()) == {2}
    return stars


def petersen():
    vertices = [i for i in range(32) if i.bit_count() == 2]
    edges = [(i, j) for i, j in combinations(vertices, 2) if not i & j]
    return [tuple(k for k, e in enumerate(edges) if i in e) for i in vertices]


def colourings(stars, target):
    """Count edge maps by explicit star permutations, allowing adjacent equal stars."""
    from itertools import permutations
    known = set()
    order = []
    remaining = list(stars)
    while remaining:
        star = max(remaining, key=lambda s: len(known.intersection(s)))
        remaining.remove(star)
        known.update(star)
        order.append(star)
    moves = {}
    for triple in target:
        for a, b, c in permutations(triple):
            for m in range(8):
                key = (a if m & 1 else -1, b if m & 2 else -1, c if m & 4 else -1)
                moves.setdefault(key, []).append((a, b, c))
    word = [-1]*len(known)

    def visit(i):
        if i == len(order):
            return 1
        a, b, c = order[i]
        key = word[a], word[b], word[c]
        count = 0
        for word[a], word[b], word[c] in moves.get(key, ()):
            count += visit(i+1)
        word[a], word[b], word[c] = key
        return count
    return visit(0)


def report(n, faces):
    hist = stats(n, faces)
    total = sum(hist.values())
    excess = sum((a+b-1)*v for (a, b, _), v in hist.items())
    diff2 = sum(2*c*v//a for (a, _, c), v in hist.items())
    diff4 = sum((a*(a-1)-2*c)*v//a for (a, _, c), v in hist.items())
    assert all(v % a == 0 for (a, _, _), v in hist.items())
    stars = dual(faces)
    tait = colourings(stars, [(0, 1, 2)])
    pet = colourings(stars, petersen())
    assert tait % 6 == 0 and pet % 60 == 0
    return total, excess, diff2, diff4, pet//60, tait//6


def direct(n, faces):
    """Independently enumerate all alternating matrices in the basis rooted at 0."""
    rows = [0]*n
    free = list(combinations(range(1, n), 2))
    t = Counter()
    for i in range(1, 1 << len(free)):
        a, b = free[(i & -i).bit_length()-1]
        rows[a] ^= 1 << b
        rows[b] ^= 1 << a
        if all((rows[a] >> b ^ rows[b] >> c ^ rows[c] >> a) & 1 for a, b, c in faces):
            t[rank(rows)] += 1
    return t


if __name__ == "__main__":
    assert __debug__, "Run without -O"
    # Negative control. The Petersen graph admits its identity edge map, but no Tait map.
    assert colourings(petersen(), [(0, 1, 2)]) == 0
    assert colourings(petersen(), petersen()) == 120
    for n, expected in [
        (6, (4, 10, 0, 0, 10, 4)),
        (7, (47, 62, 10, 2, 17, 5)),
        (8, (356, 650, 142, 26, 82, 12)),
        (9, (2919, 3794, 896, 140, 273, 21)),
        (12, (89550, 10472, 0, 2, 12, 10)),
    ]:
        faces = ico() if n == 12 else bipyramid(n-2)
        assert len(faces) == 2*n-4
        got = report(n, faces)
        print(n, got)
        assert got == expected
        if n <= 8:
            table = direct(n, faces)
            assert (table[4], table[2]) == (got[0], got[-1])
        if n >= 9:
            assert got[1] >= got[-2] + 4*got[-1]
