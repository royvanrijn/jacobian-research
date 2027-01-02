"""Exact finite checks for FIVE_FLOW_PATHS.md. Use standard Python 3."""
from itertools import combinations, product


def shifts():
    # A shift may have to be reversed at the retained edge.
    for h in range(1, 5):
        good = {t for t in range(1, 5)
                if (h + t) % 5 not in (0, t, (-t) % 5)}
        assert good == {h, (-2 * h) % 5}
        assert set(good).isdisjoint({(-t) % 5 for t in good})
        last = {t for t in range(1, 5) if (h+t) % 5 and t not in good}
        assert last == {2*h % 5} and (h+2*h) % 5 == -2*h % 5
    assert [k for k in range(1, 10) if (2*(k-1)-1) % 5 == 0] == [4, 9]
    for i in range(1, 4):
        # Open unit intervals (i,i+1) and also their internal endpoints.
        for twice in (2*i+1, 2*i+2):
            if twice < 8:
                assert twice < 6 or twice > 4


def full_dimension(rows):
    # The fourth coordinate is determined by the first three.
    if len(rows) < 4:
        return False
    base = rows[0]
    diffs = [tuple(row[i] - base[i] for i in range(3)) for row in rows[1:]]
    return any(a*(e*j-f*h) - b*(d*j-f*g) + c*(d*h-e*g)
               for (a, b, c), (d, e, f), (g, h, j) in combinations(diffs, 3))


def projections():
    # Every collection of integer lower bounds on proper subset sums.
    words = [(x, y, z, t) for x, t in product(range(-1, 2), repeat=2)
             for y, z in product(range(1, 5), repeat=2) if x+y+z+t == 5]
    assert len(words) == 28
    failed = sum(1 << i for i, (x, y, _, t) in enumerate(words)
                 if x*t*(x+y) % 5 == 0)
    assert failed.bit_count() == 18
    systems = {(1 << len(words)) - 1}
    for size in range(1, 4):
        for subset in combinations(range(4), size):
            values = [sum(w[i] for i in subset) for w in words]
            # An empty system can be dropped, as can those below rank three.
            masks = [sum(1 << i for i, v in enumerate(values) if v >= b)
                     for b in sorted(set(values))]
            systems = {s & m for s in systems for m in masks
                       if (s & m).bit_count() >= 4}
    count = [0, 0]
    for s in systems:
        if s & ~failed:
            continue
        rows = [w for i, w in enumerate(words) if s >> i & 1]
        if not full_dimension(rows):
            continue
        pairs = {(x, t) for x, _, _, t in rows}
        # Only projections with the three bounds in the proof.
        if any((u, v) not in pairs and any(x == u for x, t in pairs)
               and any(t == v for x, t in pairs)
               and any(x+t == u+v for x, t in pairs)
               for u, v in product(range(-1, 2), repeat=2)):
            continue
        assert all(abs(x+t) <= 1 for x, t in pairs)
        if not {(1, -1), (-1, 1)} & pairs:
            assert any(pairs == {(0, 0), (r, 0), (0, r)} for r in (-1, 1))
            count[0] += 1
        else:
            assert not {(1, -1), (-1, 1)} <= pairs
            if (1, -1) not in pairs:
                rows = [(-x, 5-y, 5-z, -t) for x, y, z, t in rows]
            if min(x for x, y, z, t in rows) < 0:
                rows = [(-t, 5-z, 5-y, -x) for x, y, z, t in rows]
            assert min(x for x, y, z, t in rows) == 0
            assert min(z for x, y, z, t in rows) == 1
            assert min(y+t for x, y, z, t in rows) == 3
            assert (1, 4, 1, -1) in rows
            count[1] += 1
    assert min(count) > 0
    print("full-dimensional failed systems passing the projection filter", count)


def endpoint():
    central = [((0, (1, 2)), (3, (4, 5))),
               ((6, (7, 8)), (9, (10, 11))), (12, 13)]
    branches = [[(1, 4), (7, (9, 10))], [(0, 6)], [(3, 12)],
                [(2, 5), (8, (11, 13))]]
    scaled = [-11 if i in (1, 6, 12) else 3 for i in range(14)]
    mod = [3 if i < 3 else 1 for i in range(14)]

    def leaves(branch):
        if isinstance(branch, int):
            return [branch]
        group = leaves(branch[0]) + leaves(branch[1])
        assert 3 <= abs(sum(scaled[i] for i in group)) <= 11
        assert sum(mod[i] for i in group) % 5
        return group

    outer = [sum((leaves(b) for b in side), []) for side in branches]
    assert sorted(sum((leaves(b) for b in central), [])) == list(range(14))
    assert sorted(sum(outer, [])) == list(range(14))
    assert sum(scaled) == 0 and sum(mod) % 5 == 0
    groups = [outer[0], outer[3], outer[1] + outer[2]]
    assert [sum(1 if scaled[i] > 0 else -4 for i in group)
            for group in groups] == [0, 5, -6]
    assert [sum(mod[i] for i in side) % 5 for side in outer] == [2, 4, 2, 2]
    print("14/3 example and full mod-five assignment passed")


def overlap():
    # Six cell-pair edge counts, allowing even disconnected cells.
    both = one = 0
    for ab, ac, ad, bc, bd, cd in product(range(8), repeat=6):
        x, y = ac+ad+bc+bd, ab+ad+bc+cd
        if x not in (6, 7) or y not in (6, 7):
            continue
        a, b, c, d = ab+ac+ad, ab+bc+bd, ac+bc+cd, ad+bd+cd
        if b < 8 or c < 6:
            continue
        assert (x, y, b, c, ad) == (7, 7, 8, 6, 0)
        if a >= 8 and d >= 6:
            both += 1
        if a >= 3:
            assert ab == ac+1 and a-2 <= 11
            one += 1
    assert both == 0 and one > 0
    for p0, p1, p2 in product(range(8), repeat=3):
        if p0+p1+p2 <= 7:
            n1 = 12-p0
            n2 = 2*n1-p1
            assert 12+n1+n2+(2*n2-p2+2)//3 >= 34
    assert (3*(27-14)-2*14+1)//2 == 6
    print("cell boundary checks passed, possible one-forest parameter tuples", one)


# Dual certificate for the seven triples based at u on a marked edge uv.
# Four leaf pairs off u, through two children, then a pair off v.
DENOMINATOR = 4126004
WEIGHTS = {
    "1113112433": 8936713,    "1113113324": 1037170,    "1113131324": 41214756,
    "1113131333": 64300991,    "1113132224": 50521186,    "1113132233": 31154654,
    "1113222224": 52058760,    "1113222233": 4945908,    "1113243424": 3418016,
    "1113243433": 47850818,    "1113333433": 53104793,    "1122112433": 7648353,
    "1122113333": 24402016,    "1122131324": 72488278,    "1122131333": 108635354,
    "1122132224": 93088858,    "1122132233": 81944407,    "1122222224": 59571534,
    "1122222233": 15026650,    "1122243424": 18014009,    "1122243433": 55269780,
    "1122333424": 28439741,    "1122333433": 78464899,    "1124121224": 8581356,
    "1124124424": 4222632,    "1124223433": 6838769,    "1124444424": 7526808,
    "1133124433": 16859834,    "1212131324": 35747590,    "1212132224": 8132416,
    "1212243424": 32446060,    "1213134433": 38732263,    "1213224433": 50341074,
    "1213242424": 8942719,    "1213242433": 28561767,    "1213243333": 12866364,
    "1222122224": 29929304,    "1222122233": 632979,    "1222134433": 22314654,
    "1222224424": 22361701,    "1222224433": 53750994,    "1222242424": 16222661,
    "1222242433": 116904464,    "1222243324": 10031564,    "1222243333": 97396877,
    "1222333333": 57274110,    "1244131324": 13570628,    "1244132224": 7523679,
    "1244243424": 33097953,    "1313133424": 14374863,    "1313133433": 52327581,
    "1313223424": 82132750,    "1313223433": 105503766,    "1313444424": 33104388,
    "1313444433": 43000556,    "1322133424": 17377552,    "1322133433": 43959009,
    "1322223424": 56862677,    "1322223433": 57430223,    "1322444433": 9601548,
    "1334243433": 36596355,    "1334333433": 28427746,    "1344134433": 108921958,
    "1344224424": 7217932,    "1344224433": 87112775,    "1344242424": 13569623,
    "1344242433": 8755801,    "1344243324": 6214332,    "1344243333": 3401363,
    "1344333324": 5798080,    "2222223424": 54133046,    "2234243424": 16951776,
    "2234243433": 66980127,    "2234333424": 37782059,    "2234333433": 66044455,
    "2244224424": 57000265,    "2244224433": 116224401,    "2244242424": 35133264,
    "2244242433": 83987076,    "2244243324": 23463388,    "2244243333": 63649579,
    "2433243324": 6944940,    "2434444424": 32182932,    "3333333333": 27779760,
    "3334444424": 24489854,
}


def weight(s):
    edge = (s[8] + s[9]) % 5
    if not edge:
        return 0
    k = pow(edge, -1, 5)
    pairs = [''.join(sorted(str(k*x % 5) for x in s[i:i+2]))
             for i in range(0, 10, 2)]
    arms = [''.join(sorted(pairs[i:i+2])) for i in (0, 2)]
    return WEIGHTS.get(''.join(sorted(arms)) + pairs[4], 0)


def score(s):
    # Read outward from the central vertex u towards the leaves.
    p, q, r, t, e = (sum(s[i:i+2]) % 5 for i in range(0, 10, 2))
    left, right = (p+q) % 5, (r+t) % 5
    if not all([p, q, r, t, e, left, right]):
        return 0
    assert (left+right+e) % 5 == 0
    # Three triples centred at u, then four with u as an end away from v.
    borders = [(p, q, r, t, e), (p, q, right, *s[8:]), (r, t, left, *s[8:]),
               (e, right, q, *s[:2]), (e, right, p, *s[2:4]),
               (e, left, t, *s[4:6]), (e, left, r, *s[6:8])]
    n = sum(len(set(b)) == 1 for b in borders)
    return 7 - 10*n


def partition_masks(rest, mask, zero):
    # Choose the block of the least remaining position. Skip singletons.
    if not rest:
        yield mask
        return
    first = rest & -rest
    others = rest ^ first
    subset = others
    while subset:
        block = subset | first
        yield from partition_masks(rest ^ block, mask & zero[block], zero)
        subset = (subset-1) & others


def certificate():
    # One word per scalar orbit, with the first reading fixed at 1.
    rows = [(1, *s) for s in product(range(1, 5), repeat=9) if sum(s) % 5 == 4]
    assert len(rows) == 52429
    assert len(WEIGHTS) == 85 and min(WEIGHTS.values()) > 0
    masks = {}
    digits = [[0]*5 for _ in range(10)]
    for i, row in enumerate(rows):
        value = DENOMINATOR*score(row) - weight(row)
        bit = 1 << i
        if value:
            masks[value] = masks.get(value, 0) | bit
        for j, x in enumerate(row):
            digits[j][x] |= bit
    # sums[B][r] is the bit set of words with sum r on the positions in B.
    full = (1 << len(rows)) - 1
    sums = [[full, 0, 0, 0, 0]]
    for col in digits:
        for i in range(len(sums)):
            old = sums[i]
            sums.append([sum(col[x] & old[(r-x) % 5] for x in range(1, 5))
                         for r in range(5)])
    zero = [row[0] for row in sums]
    assert zero[-1] == full
    n = 0
    for support in partition_masks(1023, full, zero):
        assert sum(v*(mask & support).bit_count() for v, mask in masks.items()) == 0
        n += 1
    assert n == 17722
    print("ten-terminal certificate passed", len(rows), "words and", n, "partitions")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    shifts()
    projections()
    endpoint()
    overlap()
    certificate()
