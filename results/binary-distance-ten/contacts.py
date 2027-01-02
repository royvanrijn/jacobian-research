"""Integer replay of the length-23 exclusion. See main.tex for the reductions."""

from collections import Counter
from functools import cache
from itertools import product, combinations
from math import comb as C, isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

# Potential table in units of 10^-11. Row offset +d for a matched
# vertex and -d for an unmatched vertex.
cert = (
    (0, 0, -2000, 0, 0),
    (0, 0, -2325571767, 0, 0),
    (416559827, 0, -2000, 0, 0),
    (936230743, 0, -2000, 0, 0),
    (1455901660, 0, -2000, 0, 0),
    (2495243492, 0, -2000, 0, 0),
    (2495243492, 0, -2000, 0, 0),
    (3014914409, 11930578, 393707393, 0, 0),
    (3534585325, 26346045, 855002362, 0, 0),
    (4054256242, 41118923, 1312961563, 0, 0),
    (4573927158, 57193189, 1767290663, 0, 0),
    (5093598074, 73873522, 2217659652, 0, 0),
    (5613268991, 91663522, 2663697272, 0, 0),
    (6132939907, 110673132, 3104984356, 0, 0),
    (6652610823, 131031925, 3541045851, 0, 0),
    (7172281740, 151150461, 3971341179, 0, 0),
    (7691952656, 174716542, 4395252537, 0, 0),
    (8211623573, 197960201, 4812070594, 0, 0),
    (8731294489, 220844233, 5220976892, 0, 0),
    (9250965405, 245624105, 5621022022, 0, 0),
    (9770636322, 272532099, 6011098335, 0, 0),
    (10290307238, 298876639, 6389905553, 0, 0),
    (10809978155, 329200724, 6755906980, 0, 0),
    (11329649071, 362386435, 7107273217, 0, 0),
    (11849319987, 398809481, 7441808987, 0, 0),
    (12368990904, 436434133, 7756856846, 0, 0),
    (12888661820, 477210790, 8049168810, 0, 0),
    (13408332736, 519670906, 8314732662, 0, 0),
    (13928003653, 569902332, 8548533131, 0, 0),
    (14497905995, 628414256, 8797797728, 0, 0),
    (15126320261, 697226935, 9063948280, 0, 0),
    (15823547206, 779039483, 9348471914, 0, 0),
    (16602586699, 877531256, 9652841924, 0, 0),
    (17480117964, 997835586, 9978353961, 0, 0),
    (18477953561, 1147310981, 10325796917, 0, 0),
    (19625264551, 1336849233, 10694791946, 0, 0),
    (20962113795, 1583205778, 11082438519, 0, 0),
    (22545319583, 1913406101, 11480434666, 0, 0),
    (24458725694, 2373719319, 11868594643, 0, 0),
    (26832445023, 3049758497, 12199032027, 0, 0),
    (29882203529, 4117626461, 12352877412, 0, 0),
    (33999830000, 5999969990, 11999938000, 0, 0),
    (39999800000, 9999949990, 9999948000, 0, 0),
    (49999750000, 49999749990, -2000, 0, 0),
    (99999500000, 0, 0, 0, 0),
    (35333156667, 0, -2000, 0, 0),
    (29999850000, 1999989990, -2235284941, -7764667059, 0),
    (24666543333, 5333306657, 10666611333, -11333276667, 0),
    (21422352781, 3244190543, 9732569658, -7361817023, 0),
    (19159372186, 2262980585, -6983650065, 10722831344, 0),
    (17875146084, 1284226092, 5791948500, -3197632213, 0),
    (16918195029, 956951045, 4981907950, -2406615200, 0),
    (16127724261, 790470759, 4819612935, -1960018042, 0),
    (15439980967, 687743283, 4881759740, -1685578889, 0),
    (14825390332, 614590626, 5005432462, -1492121902, 0),
    (14268026508, 557363814, 5130284904, -1336403317, 0),
    (13748355591, 508882628, 5221018400, -1206109582, 0),
    (13228684675, 462234555, 5214453382, -1090648832, 0),
    (12709013758, 417374231, 5118973106, -985442759, 0),
    (12189342842, 374043993, 4945360211, -893714919, 0),
    (11669671926, 328877772, 4699911487, -806088582, 0),
    (11150001009, 286946554, 4391123579, -723380706, 0),
    (10630330093, 248232964, 4017951828, -610619419, 0),
    (10110659176, 212790827, 3638309822, -541991572, 0),
    (9590988260, 179832100, 3245053202, -478708759, 0),
    (9071317344, 148083562, 2845462007, -446960221, 0),
    (8551646427, 120332168, 2425052669, -365956293, 0),
    (8031975511, 94542414, 2001153061, -315386667, 0),
    (7512304595, 73457740, 1561932675, -224608222, 0),
    (6992633678, 52549525, 1127653116, -203700006, 0),
    (6472962762, 33953176, 680435774, -144626328, 0),
    (5953291845, 16502361, 231124043, -108165902, 0),
    (5433620929, 0, -223078287, -73873532, 0),
    (4913950013, 0, -765033580, 541955294, 0),
    (4394279096, 0, -1302537270, 1136652183, 0),
    (3874608180, 0, -1836850036, 1716333527, 0),
    (3354937263, 0, -2369448644, 2290051068, 0),
    (2835266347, 0, -2890518525, 2852239882, 0),
    (2315595431, 0, -3352357975, 3340425387, 0),
    (1795924514, 0, -3817599276, 3817597276, 0),
    (1276253598, 0, -4285950840, 4285948840, 0),
    (756582681, 0, -4757153480, 4757151480, 0),
    (236911765, 0, -5230976026, 5230974026, 0),
    (0, 0, -5126811282, 5126809282, 0),
    (0, 0, -5059335236, 5059333236, 0),
    (0, 0, -3810300994, 0, 0),
    (0, 0, -3283905354, 0, 0),
    (0, 0, -2797502303, 2797500303, 0),
    (0, 0, -2325571767, 2325569767, 0),
)

scale = 10**11


def potential(cert, D=44, cap=4, plane=(22242600000, -519680000, -2258400000)):
    """Verify all induced-subgraph inequalities for the specified degree and triangle caps."""
    intercept, slope, matched = plane
    assert len(cert) == 2 * D + 1 and all(len(row) == 5 for row in cert)
    assert all(type(x) is int for row in cert for x in row)
    assert all(type(x) is int for x in plane) and slope <= 0 and matched <= 0

    def at(d, m):
        return cert[D + (d if m else -d)]

    types = [(d, m) for m in range(2) for d in range(m, D + 1)]
    for d, m in types:
        f, b, p, q, r = at(d, m)
        assert f >= intercept + slope * d + matched * m and b >= 0 and r <= 0
        for i in range(1, d - m + 1):
            assert at(d - i, m)[0] >= f + i * b, (d, m, i, at(d - i, m)[0] - f - i * b)
        if m:
            assert at(d - 1, 0)[0] >= f
            for i in range(1, d):
                assert at(d - 1 - i, 0)[0] >= at(d - 1, 0)[0] + i * b
        else:
            assert (d + 1) * f <= scale + d * p + 2 * (d // 2) * r
        for e, n in types:
            F, B, P, Q, R = at(e, n)
            if d > m and e > n:
                for x, y in product(range(m + 1), range(n + 1)):
                    if x + y >= min(d, e):
                        continue
                    assert (
                        p + x * q + y * r + P + y * Q + x * R
                        <= (e - 1 - x - y) * b + (d - 1 - x - y) * B
                    ), (d, e, x, y)
            if m and n:
                for t in range(min(cap, d - 1, e - 1) + 1):

                    def loss(d, e):
                        f, b, p, q, r = at(d, 1)
                        return (
                            (d + 1) * f
                            - (d - 1) * p
                            - t * q
                            - (d - 1) // 2 * 2 * r
                            - (e - 1 - t) * (at(d - 1, 0)[0] - f)
                        )

                    assert loss(d, e) + loss(e, d) <= 2 * scale, (d, e, t)


def obstruction(e, F, L=None):
    for r in range(e // 2 + 1):
        # h bounds the matching left after r deletions.
        n = 149 - r
        h = e - 2 * r
        B = 280 * r + 8 * r * r
        G = (
            (47084 + F + 64 * e) // 48 - 2 * r
            if L is None
            else (47084 + F + 64 * h - 2 * L * r) // 48
            + min(r * r // 4, (20 * r + 3 * r * r) // 24)
        )
        G = min(
            G,
            (47084 + F + 64 * h - 632 * r + isqrt(4 * F * (B + 32 * e))) // 48
            + min(r * r // 4, (20 * r + 3 * r * r) // 24),
        )
        t = (2224260 * n - 103936 * G - 451680 * h + 9999999) // 10000000
        if t <= 20:
            return (r, "low")
        if t <= 21:
            S = (316 * 21 + isqrt(4116 * F) + 32 * e) // 24
            if S >= 438 - e:
                return (r, "high", S)
        if (316 * 22 + isqrt(4224 * F) + 32 * e) // 24 >= 508 - 22 - 8 - e:
            return (r, "large")


@cache
def internal(n, e):
    if n < 3:
        return 0
    z = min(abs(e - j * (n - j)) for j in range(n))
    return min(
        max(i * (n - 1 - i), (n * i + 2) // 3) for i in range(z, C(n - 1, 2) + 1)
    )


def both(n, s, e, c):
    if n < 2:
        return 0
    g = internal(n, e)
    if not s:
        return g
    f = max(0, s * (C(n, 2) - e) - n * c + (c * c + s - 1) // s)
    return (
        g
        + f
        + max(
            0, (s * C(n, 3) - s * g - (n - 2) * f + max(s, n - 2) - 1) // max(s, n - 2)
        )
    )


def coarse_profiles(m):
    w = 23 - m
    for a in range(C(m, 2) + 1):
        for b in range(C(w, 2) + 1):
            if (a + b - w) % 2:
                continue
            for c in range(0, m * w + 1, 2):
                base = 32560 - 560 * w - 176 * (a + b + c)
                if base < 21 * 256:
                    break
                if w % 2 == 0 and 2 * b + c < w or m % 2 == 0 and 2 * a + c < m:
                    continue
                cost = base - 48 * (both(m, w, C(m, 2) - a, c) + both(w, m, b, c))
                if cost >= 21 * 256:
                    yield cost, a, b, c


def mixed(m):
    for cost, a, b, c in coarse_profiles(m):
        if m not in (1, 22, 23):
            yield cost, a, b, c, 0, 0
            continue
        n = max(m, 23 - m)
        s = 23 - n
        l = b if m == 1 else C(n, 2) - a
        for j in range((n if n % 2 else n // 2) + 1):
            if n % 2 and j % 2:
                continue
            k = n - j
            need = (
                (c if j % 2 else n - c)
                if m == 1
                else ((n - c if j % 2 else c) if m == 22 else j)
            )
            for z in range(abs(l - j * k), l + 1, 2):
                if 2 * z < need:
                    continue
                # Minimum switch with z defects, t crossing the cut.
                g = max(
                    (n * z + 2) // 3,
                    z * (n - 1 - z),
                    z * (n - 2) - 2 * C(2 * z - need + 1, 2),
                )
                t = (z + j * k - l) // 2
                g = max(g, (z - t) * min(j, k) - (n - 2) * t)
                f = max(
                    0, s * (C(n, 2) - n * n // 4 - z), s * (C(n, 2) - l) - c * (n - c)
                )
                v = min(cost, 32560 - 560 * (23 - m) - 176 * (a + b + c) - 48 * (g + f))
                if v >= 21 * 256:
                    yield v, a, b, c, j, t


def even_lists(n, budget, parity, reserve=544):
    """Even graph degrees, descending. Bound the number of odd triangles."""
    for b in range(parity, (budget - reserve) // 176 + 1, 2):

        def extend(prefix, left, top, stars):
            places = n - len(prefix)
            if (
                left > places * top
                or 176 * b + 48 * ((stars + 2) // 3) + reserve > budget
            ):
                return
            if left:
                for a in range(min(left, top), (left - 1) // places, -2):
                    k = len(prefix) + 1
                    if 2 * b - left + a <= k * (k - 1) + min(
                        left - a, k * (places - 1)
                    ):
                        yield from extend(
                            prefix + [a], left - a, a, stars + abs(b - a * (n - a))
                        )
                return
            d = tuple(prefix + [0] * places)
            if any(
                sum(d[:k]) > k * (k - 1) + sum(min(k, x) for x in d[k:])
                for k in range(1, len(prefix) + 1)
            ):
                return
            # Lower bound common neighbors along oriented edges.
            common = sum(
                sum(max(0, x + y - n) for y in sorted(d[:i] + d[i + 1 :])[:x])
                for i, x in enumerate(prefix)
            )
            h = max(
                (stars + b * places + 2) // 3,
                n * b - sum(x * x for x in d) + 4 * ((common + 5) // 6),
            )
            if 176 * b + 48 * h + reserve <= budget:
                yield b, d, h

        yield from extend([], 2 * b, n - 1, 0)


def masses(cost):
    for u in range(cost // 1120 + 1):
        for v in range((cost - 1120 * u) // 352 + 1):
            yield u, v


def slice_possible(n, v, pair, G, e):
    # Split ordinary columns according to link lengths >=9, 5..8 and <=4.
    a = max(0, 9 - v)
    t = max(0, 5 - v)
    for big in range(n + 1):
        for mid in range(n - big + 1):
            floor = 96 * (big * a + mid * t)
            if floor > G:
                break
            s = n - big - mid
            if s and 1056 * (219 - 4 * e) > 11 * G + 3 * pair:
                continue
            if (2 * s + mid) * (1056 * 219 - 3 * (pair + G - floor)) <= 2 * (
                1056 * 48 * e + 33 * G
            ):
                return True
    return False


def short_impossible(n, v, pair, G, e):
    # Try the floor of the smallest cost assigned to one ordinary column.
    for i in range(G // (96 * n) + 1):
        if i >= 3 or i + v > 6 or 219 - (3 * i + 2) <= 4 * e:
            return False
        aligned = (70 + 6 * i) // 4
        if 352 * (219 - max(4 * e, 2 * e + 6 * aligned)) <= pair + G - 96 * n * i:
            return False
    return True


def zero(counts):
    for b, d, h in even_lists(23, 19680, 1, reserve=256 * 21):
        counts["lists"] += 1
        if b == 3:
            h = max(h, 61)
        cost = 19680 - 176 * b - 48 * h
        r = d.count(0)
        for u, v in masses(cost - 256 * 21):
            for vm in range(min(v, b) + 1):
                pair = 352 * vm + 1056 * (v - vm)
                g = 96 * (
                    (max(0, 23 - u - 2 * v) + 2) // 3
                    if v % 2 == 0
                    else (max(0, 2 - u) + 2) // 3 if v == 1 else 0
                )
                size = max(r, d[0] + d[1] - 44 + d[2:].count(2))
                if u % 2:
                    g = max(g, 96 * (C(size, 2) - size * size // 4 - v))
                L = 300 - 4 * b - 8 * (u + v)
                if b > 20:
                    miss = 42 - (d[0] + d[1] - 2)
                    tail = b - d[0] - d[1] + 1
                    L = max(L, 256 - 4 * (miss + tail) - 8 * (u + v))
                for e in range((cost - pair - g - 1120 * u) // 256, 20, -1):
                    F = 276 + 8 * (23 + b) + (cost - 256 * e - g) // 22
                    counts["budgets"] += 1
                    if not obstruction(e, F, L):
                        continue
                    G = cost - 1120 * u - pair - 256 * e
                    n = max(0, r - u)
                    counts["past graph"] += 1
                    if not slice_possible(n, v, pair, G, e):
                        continue
                    counts["past slices"] += 1
                    if (
                        n
                        and u % 2 == 0
                        and v <= 5
                        and short_impossible(n, v, pair, G, e)
                    ):
                        continue
                    if n and not u % 2 and v in (6, 7):
                        if v == 6 and G < 96 * n:
                            continue
                        if (
                            v == 7
                            and G < 192 * (n - 2 * (v - vm))
                            and n - (v - vm) - G // 384 >= 13
                            and 352 * (447 - 4 * v - 8 * (e + 4)) > pair + 3 * G
                        ):
                            continue
                    R = size - u
                    R -= 2 * (v - vm) + (vm if size > r else 0)
                    if not v % 2 and 96 * R > G:
                        continue
                    K = R - G // 192
                    if K > 0 and v % 2:
                        K = R - G // 384
                    if K >= 13 and v % 2:
                        if u == 0 and 1144 + 8 * b - 16 * v > 32 * (e + 4):
                            continue
                    # A cheapest link is a single positive displacement on a mark.
                    assert (
                        n >= 18
                        and v == 6
                        and u == 0
                        and vm == b
                        and 96 * n <= G < 96 * (n + 5)
                    )
                    assert G - 96 * n < 704
                    assert (
                        352 * (219 - max(4 * e, 2 * e + 102)) > pair + G - 96 * n
                        and 218 > 4 * e
                    )
                    yield b, e, G


def controls():
    """Compare small-graph counts and the summed potential loss with direct deletion."""
    # Component sizes and support costs for a fixed triple label.
    for k, target in [(21, 48), (17, 42), (15, 39), (14, 36), (11, 33)]:
        cost = (0, 3, 4, 4, 4, 7, 8)
        bound = max(
            sum(sizes) + (k - used) // 3
            for sizes in product((0, 2, 3, 4, 5, 6), repeat=3)
            if (used := sum(cost[t] for t in sizes)) <= k
        )
        assert max(3 * bound, k + 16) <= target
    vertices = range(5)
    pairs = list(combinations(vertices, 2))
    triples = list(combinations(vertices, 3))
    total = 0
    for marks in product(range(2), repeat=len(pairs)):
        edges = {edge for edge, flag in zip(pairs, marks) if flag}
        triples_with_edges = [set(combinations(t, 2)) & edges for t in triples]
        triangles = [t for t in triples_with_edges if len(t) == 3]
        odd = sum(len(t) % 2 for t in triples_with_edges)
        assert odd >= internal(5, len(edges))
        assert odd == 5 * len(edges) - sum(
            sum(i in e for e in edges) ** 2 for i in vertices
        ) + 4 * len(triangles)
        for size in range(3):
            for matching in combinations(sorted(edges), size):
                if len(set().union(*matching)) != 2 * size or any(
                    t.isdisjoint(matching) for t in triangles
                ):
                    continue

                def value(sub):
                    present = [e for e in edges if sub.issuperset(e)]

                    def index(i):
                        degree = sum(i in e for e in present)
                        return (
                            degree
                            if any(i in e and e in matching for e in present)
                            else -degree
                        )

                    return sum(cert[44 + index(i)][0] for i in sub)

                losses = 0
                whole = set(vertices)
                for i in vertices:
                    rest = whole - {i}
                    for e in edges:
                        if i in e:
                            rest.difference_update(e)
                    losses += value(whole) - value(rest)
                assert losses <= 5 * scale
                total += 1
    print("Direct five-vertex checks", total)


def replay(table=cert):
    potential(table)
    for e in range(21):
        assert not obstruction(e, 276 + (32560 - 256 * e) // 22)
    print("Potential verified. Exceptional weights 0 through 20 excluded.")
    for m in range(1, 24):
        profiles = budgets = 0
        for cost, a, b, c, j, t in mixed(m):
            profiles += 1
            for e in range(21, (cost - 544) // 256 + 1):
                budgets += 1
                F = 276 + 8 * (23 - m + a + b + c) + (cost - 256 * e) // 22
                L = (
                    None
                    if m > 2
                    else 300 - 4 * (m + a + b + c) - 8 * ((cost - 256 * e) // 352)
                )
                assert not obstruction(e, F, L), (m, a, b, c, j, t, e, F, L)
        if profiles:
            print("class, profiles, budgets", m, profiles, budgets)
    counts = Counter()
    final = list(zero(counts))
    print("class 0", dict(counts))
    print("cancelled (b,e,G)", final)
    assert sorted(final) == [(3, 38, 2272), (3, 39, 2016), (5, 37, 1952)]


if __name__ == "__main__":
    replay()
    controls()
