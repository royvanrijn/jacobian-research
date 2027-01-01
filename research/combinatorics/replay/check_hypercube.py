"""Ordered interval triples. Run with Python 3.10+ and assertions enabled."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, log2

CUBE = range(16)
SIZE = 423263232
COUNTS = (11342488435149392640, 20472912882442460160, 29247773592317575680,
          20176939189438940160, 11079602433175207680)


def check_rate(n, size, total):
    assert total >= 2*size**2 - size
    assert total**25 * 11**(3*n) < size**75
    print(n, size, total, -log2(total/size**3)/(2*n))


def layers(n, weights):
    """Count by the intersection size of the two endpoint supports."""
    m = sum(comb(n, i) for i in weights)
    u = 0
    for i, j, k in product(weights, repeat=3):
        for t in range(max(0, i+j-n), min(i, j, k)+1):
            u += comb(n, i)*comb(i, t)*comb(n-i, j-t)*comb(i+j-2*t, k-t)
    check_rate(n, m, u)
    return m, u


def walsh(a):
    a = list(a)
    for bit in (1, 2, 4, 8):
        for i in CUBE:
            if not (i & bit):
                j = i | bit
                a[i], a[j] = a[i]+a[j], a[i]-a[j]
    return a


def profiles():
    # If Hs=8e then s=He/2 and each weight is (6-(He)_i)/4.
    for e in product((-1, 1), repeat=16):
        h = walsh(e)
        if all(v in (-6, -2, 2, 6) for v in h):
            w = tuple((6-v)//4 for v in h)
            assert walsh(3-2*j for j in w) == [8*v for v in e]
            assert w.count(1)+w.count(2) == 10
            yield w


def actions():
    # Affine changes of block index and complementation on affine hyperplanes.
    for b in (1, 2, 4, 8):
        yield tuple(i ^ b for i in CUBE), 0
        yield tuple(CUBE), b
        for c in (1, 2, 4, 8):
            if c != b:
                yield tuple(i ^ (c if i & b else 0) for i in CUBE), 0


def orbit(start, generators):
    seen = {start}
    todo = [start]
    while todo:
        w = todo.pop()
        for p, b in generators:
            u = tuple(3-w[j] if i & b else w[j] for i, j in enumerate(p))
            if u not in seen:
                seen.add(u)
                todo.append(u)
    return seen


def local():
    # Entries count triples, and their incidences with 000 and 111 positions.
    d = {(i, j, k): [0, 0, 0] for i, j, k in product(range(4), repeat=3)}
    for x, y, z in product(range(8), repeat=3):
        if (x ^ z) & (y ^ z):
            continue
        a = d[x.bit_count(), y.bit_count(), z.bit_count()]
        a[0] += 1
        a[1] += 3 - (x | y | z).bit_count()
        a[2] += (x & y & z).bit_count()
    assert tuple(map(sum, zip(*d.values()))) == (216, 108, 108)
    return d


def count():
    words = sorted(profiles())
    assert len(set(words)) == len(words) == 14336
    assert sum(comb(2, w[0])*3**(10-(w[0] in (1, 2))) for w in words) == SIZE
    extreme = (0, 1, 2, 4, 8, 15)
    x = tuple(0 if i in extreme else 2 for i in CUBE)
    assert orbit(x, list(actions())) == set(words)

    # Permute the six exceptional blocks by adjacent transpositions.
    generators = []
    for a, b in zip(extreme, extreme[1:]):
        p = list(CUBE)
        p[a], p[b] = b, a
        for i in CUBE:
            if i not in extreme:
                p[i] = p[0]
                for bit in (1, 2, 4, 8):
                    if i & bit:
                        p[i] ^= p[0] ^ p[bit]
        assert sorted(p) == list(CUBE) and tuple(x[i] for i in p) == x
        assert all(p[i ^ j] == p[i] ^ p[j] ^ p[0] for i, j in product(CUBE, repeat=2))
        generators.append((p, 0))

    # Group terms by the local weight triple at a marked block.
    d = local()
    entries = [[[d[i, j, k][0] for k in range(4)] for j in range(4)] for i in range(4)]
    unseen = set(words)
    marks = Counter()
    total = orbits = 0
    for y in words:
        if y not in unseen:
            continue
        family = orbit(y, generators)
        assert family <= unseen
        unseen.difference_update(family)
        orbits += 1
        rows = [entries[i][j] for i, j in zip(x, y)]
        for z in words:
            ways = 1
            for row, k in zip(rows, z):
                ways *= row[k]
                if not ways:
                    break
            if ways:
                ways *= len(family)
                total += ways
                for index in zip(x, y, z):
                    marks[index] += ways
    assert not unseen and sum(marks.values()) == 16*total
    assert len(words)*total == 553918299195141457920
    counts = Counter()
    for (i, j, k), v in marks.items():
        ways, zeros, ones = d[i, j, k]
        assert v % ways == 0
        gap = i+j-2*k
        counts[gap] += v//ways*zeros
        counts[-gap] += v//ways*ones
    # Coordinate transitivity and global complementation give 48*2 equal sums.
    assert sum(counts.values()) == sum(counts[i] for i in range(-2, 3))
    assert all(len(words)*counts[i] == 96*v for i, v in enumerate(COUNTS, -2))
    print("Profiles, second-profile orbits, triples per first profile", len(words), orbits, total)
    check_rate(47, SIZE, sum(COUNTS))
    assert sum(COUNTS)**225 * 2**(94*47) < SIZE**675


def ln_bounds(x):
    # 1 <= x <= 2. Bound the omitted odd powers by a geometric series.
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    lo = 2*sum(z**i/i for i in range(1, 23, 2))
    return lo, lo + 2*z**23/(23*(1-z*z))


def rate():
    r = Q(160, 159)
    v = sum(t*r**d for d, t in enumerate(COUNTS, -2))
    assert v == Q(5186376144441519575093847, 56180)
    a, b = ln_bounds(SIZE**3/v/2**19)
    c, d = ln_bounds(Q(2))
    assert Q(20901816672, 10**11) < (19+a/d)/94 < (19+b/c)/94 < Q(20901816673, 10**11)
    print("Weighted rate", log2(SIZE**3/v)/94)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    assert layers(20, (7, 12)) == (203490, 26646341337630)
    assert layers(36, (14, 21)) == (9364199760, 25854995098755848640433680)
    assert layers(43, range(2, 44, 8)) == (1032011954688, 4627441504692957846715358415360)
    count()
    rate()
