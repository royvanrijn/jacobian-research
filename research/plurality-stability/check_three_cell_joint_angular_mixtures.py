"""Mixed single and joint angular prices for the balanced three-cell comparison."""

import argparse
import hashlib
import json
from bisect import bisect_right
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import permutations
from math import factorial, lcm

import numpy as np
from flint import arb, ctx, fmpz_mat

import check_three_cell_angular_variance_mixtures as av
from check_three_cell_scaled_hermite_chord import enclose, simplex_terms

ms, A = av.ms, av.START
UNIT = 2**48
SCALE = 2**24


# Dyadic underestimates of both gamma masses and polar coefficients.
def below(x):
    return max(0, int((x.lower() * UNIT).floor().unique_fmpz()))


def mass_table(edges, top):
    ctx.prec = 200
    d = enclose(1 - A * A)
    cuts = [-enclose(x).log() / d for x in edges[:-1]]
    mass = {}
    coeff = {}
    for n in range(1, top + 1):
        alpha = 1 + arb(n) / 2
        tail = [x.gamma_upper(alpha, 1) for x in cuts] + [arb(0)]
        mass[n] = [below(a - b) for a, b in zip(tail[:-1], tail[1:], strict=True)]
        assert sum(mass[n]) <= UNIT
        coeff[n] = d * enclose((2 * A) ** n) * alpha.gamma() ** 2 / factorial(n)
    return mass, coeff


def weighted(matrix, weights):
    return fmpz_mat([[v * w for v, w in zip(row, weights, strict=True)] for row in matrix])


def covariance(packets):
    grids = [tuple(map(Q, p["edges"])) if "edges" in p else av.FULL.edges for p in packets]
    edges = sorted(set().union(*grids), reverse=True)
    maps = []
    for grid in grids:
        assert grid[0] == 1 and grid[-1] == 0
        neg = [-x for x in grid]
        assert all(x < y for x, y in zip(neg[:-1], neg[1:], strict=True))
        maps.append([bisect_right(neg, -x) - 1 for x in edges[:-1]])
    degrees = [p["resolution"][2] for p in packets]
    probes = [p["price"]["probes"] for p in packets]
    mass, coeff = mass_table(edges, max(degrees))
    dim = 3 * len(packets)
    total = np.zeros((dim, dim), dtype=object)
    # Within each degree block, all participating probes have the same support in n.
    for m in range(1, max(map(len, probes)) + 1):
        start = m
        for end in sorted(set(degrees)):
            ns = range(start, end + 1, 2)
            start += 2 * len(ns)
            if not ns:
                continue
            active = [i for i, g in enumerate(probes) if len(g) >= m and degrees[i] >= end]
            if not active:
                break
            labels = [3 * i + j for i in active for j in range(3)]
            vals = [[probes[i][m - 1][k][j] for k in maps[i]] for i in active for j in range(3)]
            x = fmpz_mat(vals)
            w = [below(coeff[n] * av.FULL.q(n, m) / (m * arb.pi()) ** 2) for n in ns]
            mu = fmpz_mat([mass[n] for n in ns])
            sums = x * mu.transpose()
            diag = (
                fmpz_mat([[v * sum(mass[n]) for v, n in zip(w, ns, strict=True)]]) * mu
            ).tolist()[0]
            block = (
                weighted(vals, diag) * x.transpose() - weighted(sums.tolist(), w) * sums.transpose()
            )
            total[np.ix_(labels, labels)] += np.array(block.tolist(), dtype=object)
    return total


def distances(gram, labels):
    index = np.array(labels).T
    G = sum(gram[np.ix_(j, j)] for j in index)
    S = G.diagonal()
    dist = S[:, None] + S[None, :] - 2 * G
    assert (dist >= 0).all()
    return np.array(
        [[int(v * 10**13 // (UNIT**3 * SCALE**2)) for v in row] for row in dist], dtype=np.int64
    )


B, C = Q(".9035"), Q(".906")
REL, ABS = Q(".0436"), Q(".000061")
ALPHA, GAMMA = Q(".390"), Q(".01446")
# WC1 index, rescaling, new linear coefficients and cap in trillionths
RIGHT = (
    (10, "1", [-314743, -61005, 375748], 298606883),
    (9, "3/4", [-272882, 10252, 262631], 161895448),
    (10, "3/4", [-236058, -45754, 281811], 158162809),
)


def packets_at_a():
    old = ms.read("weighted")["right"]
    singles = [(p, Q(c)) for p, c in old]
    for i, factor, bound in av.EXTRA:
        singles.append((av.rescale(old[i][0], Q(factor)), Q(bound, 10**12)))
    data = ms.read("contact_9025")
    joint = [r for r, _ in ms.read("global_prices")["joint"]] + data["new"]
    pairs = [(joint[int(i)], Q(c)) for i, c in data["right_caps"].items()]
    assert len(singles) == 26 and len(pairs) == 29 and ms.prices.SCALE == SCALE
    return singles, pairs


def bank():
    singles, pairs = packets_at_a()
    packets = [p for p, c in singles + pairs]
    gram = covariance(packets)
    joint, theta = ms.prices.joint_rows(pairs)
    rows, labels = [], []
    for i, (p, c) in enumerate(singles + pairs):
        for perm in permutations(range(3)):
            labels.append([3 * i + j for j in perm])
            if i < len(singles):
                a, b, d = (Q(p["price"]["eta"][j], SCALE) for j in perm)
                tau = Q(p["tau"])
                assert tau > 0
                rows.append([c, a - b, b - d, 0, 0, tau, 0, 0])
    count = len(rows)
    rows.extend([*row, *theta] for row in joint)
    assert len(rows) == len(labels) == 330
    return rows, distances(gram, labels), count


def right_packets():
    old = ms.read("weighted")["right"]
    for i, factor, eta, cap in RIGHT:
        p = av.rescale(old[i][0], Q(factor))
        schedule = [[u, str(min(Q(".999"), Q(c) + Q(".01")))] for u, c in p["schedule"]]
        yield dict(
            p,
            schedule=schedule,
            tau=str(Q(p["tau"]) + Q(".09")),
            tail=".0011",
            price=dict(p["price"], eta=eta),
        ), Q(cap, 10**12)


def right_rows():
    for packet, cap in right_packets():
        a, b, d = sorted(Q(z, SCALE) for z in packet["price"]["eta"])
        tau = Q(packet["tau"])
        assert tau > 0
        yield [cap, a - b, b - d, 0, 0, tau, 0, 0]


def verify_right(job):
    packet, cap = job
    assert ms.prices.evaluate((C, packet)) <= cap
    print("verified right price", cap, flush=True)


def nominate(price, distance):
    # Active set search on the simplex. Use the worst corner of each price.
    # Only the output weights survive in the proof.
    ids = [int(price.argmin())]
    a = np.array([1.0])
    for _ in range(60):
        grad = price - distance[:, ids] @ a
        k = int(grad.argmin())
        if k in ids or grad[k] >= grad[ids] @ a - 1e-12:
            break
        ids.append(k)
        a = np.append(a, 0.0)
        while True:
            d = distance[np.ix_(ids, ids)]
            p = price[ids]
            mat = d[1:, 1:] - d[:1, 1:] - d[1:, :1]
            rhs = p[1:] - p[0] - d[1:, 0]
            vals = np.linalg.lstsq(mat, rhs, rcond=1e-11)[0]
            b = np.r_[1 - vals.sum(), vals]
            if b.min() >= -1e-12:
                a = b
                break
            steps = np.where(b < 0, a / np.maximum(a - b, 1e-30), np.inf)
            i = int(steps.argmin())
            a = np.delete(a + steps[i] * (b - a), i)
            ids.pop(i)
    return [(i, max(0, round(float(z) * 10**7))) for i, z in zip(ids, a, strict=True)]


def combine(rows, dist, weights):
    assert len({i for i, v in weights}) == len(weights)
    total = sum(v for i, v in weights)
    assert total > 0 and all(v >= 0 for i, v in weights)
    linear = [sum(Q(v, total) * rows[i][k] for i, v in weights) for k in range(8)]
    linear[0] -= Q(
        sum(v * w * int(dist[i, j]) for i, v in weights for j, w in weights if i < j),
        10**13 * total**2,
    )
    return linear


def pair_obstruction(rows, dist):
    # This point of the relaxed moment region tests the price family only.
    x, y, u, v = map(Q, (".0247", ".0345", "0", ".02"))
    e = 2 * (x * x + y * y - x * y)
    z = [1, x, y, u, v, e, (4 * x - 2 * y) * u + (4 * y - 2 * x) * v, 2 * (u * u + v * v - u * v)]

    def at(row):
        return sum(a * b for a, b in zip(row, z, strict=True))

    threshold = Q(".000058")
    p = [at(row) + threshold for row in rows]
    assert min(p) > 0
    for i, pi in enumerate(p):
        for j in range(i):
            d = Q(int(dist[i, j]), 10**13)
            linear = p[j] - pi - d
            if -2 * d < linear < 0:
                assert 4 * d * pi > linear**2
    assert min(REL * e, ABS, min(ALPHA * at(r) + GAMMA * e for r in right_rows())) > threshold
    triple = combine(rows, dist, [(84, 294), (72, 381), (90, 325)])
    assert at(triple) < -Q(".0000618")
    print("checked pair obstruction and triple", float(at(triple)), flush=True)

    # Lower bound for every mixture at this point. Before flooring, D is
    # conditionally negative semidefinite. Add a unit to bound each entry.
    test = [(84, 293654), (72, 381142), (90, 325204)]
    assert sum(v for i, v in test) == 10**6
    half = sum(int(dist[i, j]) * v * w for i, v in test for j, w in test)
    for k, pk in enumerate(p):
        grad = sum((int(dist[k, i]) + 1) * v for i, v in test)
        lower = pk - threshold - Q(grad, 10**19) + Q(half, 2 * 10**25)
        assert lower > -Q(".000062")
    target = Q(".9036")
    s = ms.noise(A)
    fraction = (s - ms.noise(target)) / (s - ms.noise(Q(".9165")))
    t = (s - ms.noise(target)) / (s - ms.noise(C))
    assert fraction * enclose(Q(".2753") * e) > (1 - fraction) * s * enclose(Q(".000062"))
    for r in right_rows():
        debit = t * ms.noise(C) * enclose(at(r)) + t * (1 - t) * enclose(Q(".02422") * e)
        assert debit > (1 - t) * s * enclose(Q(".000062"))
    spectral_obstruction(target)


def spectral_obstruction(target):
    # The normalized series adds a very high degree tail to this polynomial.
    ctx.prec = 200

    def f(x):
        return (
            344184 * x + 114741 * x**2 + 11730 * x**8 + 122031 * x**9 + 6413 * x**10
        ) / 10**6

    cut = enclose(Q(".9995"))
    tiny = enclose(Q(1, 10**10))
    mass = arb(2) / 3 - f(arb(1))
    assert f(arb(-1)) > -arb(1) / 3
    assert 0 < mass < 1 and cut**49999 < tiny
    assert (8 * (1 - cut)) ** 4 < (mass / 2) ** 4 * (1 - cut)
    assert f(enclose(A)) + tiny < simplex_terms(enclose(A))[0] - enclose(Q(".000062"))
    assert f(enclose(target)) > simplex_terms(enclose(target))[0] + enclose(Q(".000002"))

    def rotation(x):
        return 2 * f(x) - f(2 * x**2 - 1)

    def verify(left, right, rotate, depth=0):
        assert depth < 30
        mid = (left + right) / 2
        if rotate:
            error = 300 * (right - left) ** 2 / 8 + 2 * tiny
            if all(rotation(x) + error < arb(2) / 3 for x in (left, right)):
                return
        else:
            y = left if left.is_zero() else mid
            value, slope, _ = simplex_terms(y)

            def below_tangent(x):
                return x.is_zero() or f(x) + tiny * x < value + (x - y) * slope

            if all(below_tangent(x) for x in (left, right)):
                return
        verify(left, mid, rotate, depth + 1)
        verify(mid, right, rotate, depth + 1)

    verify(arb(0), cut, True)
    verify(arb(0), enclose(B), False)
    print("verified mixture floor and normalized spectral obstruction", flush=True)


def cover(rows, dist, count, *, cutoff=Q(".012"), rel=REL, absolute=ABS,
          alpha=ALPHA, gamma=GAMMA, correction=None):
    if correction is None:
        pair_obstruction(rows, dist)
    counts = Counter()
    table = np.array(rows, float)
    distances_float = dist.astype(float) / 10**13
    right = list(right_rows())
    scale = 2**28

    def visit(x, y, s, u, v, t):
        if (
            x - s > 2 * (y + s)
            or y - s > 2 * (x + s)
            or 1000 * (x - s) >= 138 * scale
            or 1000 * (y - s) >= 115 * scale
            or (1000 * (x + s) <= 115 * scale and 1000 * (y - s) >= 105 * scale)
            or (1000 * (x - s) >= 124 * scale and 10000 * (y - s) >= 862 * scale)
            or 1000 * max(abs(u) - t, abs(v) - t, abs(u - v) - 2 * t) > 405 * scale
        ):
            counts["outside"] += 1
            return
        xy = list(ms.corners(x, y, s))
        high = max(e for _, _, e in xy)
        if high * cutoff.denominator**2 <= (cutoff.numerator * scale) ** 2:
            counts["inner"] += 1
            return
        joint = 250 * s <= scale and high * 1000**2 > (84 * scale) ** 2
        for n in ([count, len(rows)] if joint else [count]):
            uv = list(ms.corners(u, v, t)) if n > count else [(0, 0, 0)]
            corners = [
                (
                    scale**2,
                    X * scale,
                    Y * scale,
                    U * scale,
                    V * scale,
                    e,
                    (4 * X - 2 * Y) * U + (4 * Y - 2 * X) * V,
                    f,
                )
                for X, Y, e in xy
                for U, V, f in uv
            ]
            cost = (table[:n] @ np.array(corners, float).T / scale**2).max(axis=1)
            weights = nominate(cost, distances_float[:n, :n])
            p = combine(rows, dist, weights)

            # Upper bounds on the whole box, after clearing denominators.
            def maximum(row):
                den = lcm(*(c.denominator for c in row))
                ints = [int(den * c) for c in row]
                return Q(
                    max(sum(a * b for a, b in zip(ints, z, strict=True)) for z in corners),
                    den * scale**2,
                )

            norm = Q(high, scale**2)

            def accept(row):
                upper = maximum(row)
                if rel is None:
                    return "absolute" if upper + absolute < 0 else None
                if upper + rel * norm < 0:
                    return "relative"
                if upper + absolute < 0:
                    return "absolute"
                if n == count and norm < Q(".0025"):
                    for k, r in enumerate(right):
                        if upper + alpha * maximum(r) + gamma * norm < 0:
                            return "short " + str(k)

            case = accept(p)
            if case is None and correction is not None and n == count and 1400 * s < scale:
                delta = correction(weights, Q(x, scale), Q(y, scale))
                case = accept([v + d for v, d in zip(p, delta, strict=True)])
                if case is not None:
                    counts["radial"] += 1
            if case is not None:
                counts[case] += 1
                counts["size", len(weights)] += 1
                if any(i >= count and a for i, a in weights):
                    counts["joint"] += 1
                    if any(i < count and a for i, a in weights):
                        counts["mixed"] += 1
                return
        if joint and t > 2 * s:
            assert t % 2 == 0
            for U, V, _ in ms.corners(u, v, t // 2):
                visit(x, y, s, U, V, t // 2)
        else:
            assert s % 2 == 0, (x / scale, y / scale, u / scale, v / scale)
            for X, Y, _ in ms.corners(x, y, s // 2):
                visit(X, Y, s // 2, u, v, t)

    visit(scale // 8, scale // 8, scale // 8, 0, 0, scale // 2)
    print("cover", dict(counts), flush=True)


def endpoint_comparisons():
    ctx.prec = 256
    v, u, h, k, ell = map(Q, (".9476", ".42", "6.21461", ".44981", "5.83984"))
    w = 2 * v * v - 1
    gap = B - A
    assert 0 < w < v and 0 < u < A < B < v < 1 and 0 < h * gap < 1
    for n in range(1, 50):
        assert (B**n - A**n) / gap + h * A**n < k * u**n + ell * (2 * v**n - w**n), n
    assert (50 / B + h) * (B / v) ** 50 < ell and 51 * B < 50 * v
    ta = simplex_terms(enclose(A))[0]
    tb, db, _ = simplex_terms(enclose(B))
    slack = tb - (
        enclose(1 - h * gap) * (ta - enclose(ABS))
        + enclose(gap) * (enclose(k) * simplex_terms(enclose(u))[0] + enclose(2 * ell / 3))
    )
    assert slack > enclose(Q(".0000005"))
    assert ta - enclose(ABS) < tb - enclose(gap) * db
    s0 = ms.noise(A)
    t = (s0 - ms.noise(B)) / (s0 - ms.noise(C))
    assert 0 < t < 1
    assert enclose(Q(".02422")) * t * t < enclose(Q(".0327")) * s0
    assert t * ms.noise(C) / ((1 - t) * s0) < enclose(ALPHA)
    assert t * enclose(Q(".02422")) / s0 < enclose(GAMMA) < enclose(av.REL)
    z = (s0 - ms.noise(B)) / (s0 - ms.noise(Q(".9165")))
    assert (1 - z) * s0 * enclose(REL) > z * enclose(Q(".2753"))
    print("absolute slack", slack.lower(), "short chord fraction", t.upper(), flush=True)


def inner(case):
    data = ms.read("contact_9025")["annuli"][0]
    assert data["bounds"] == [".006", ".012"] and not data["grouped_contrasts"]
    if case == "ball":
        raw = ms.band.files(Q(".9005"))[0].read_bytes()
        assert (
            hashlib.sha256(raw).hexdigest()
            == "622588eea30879c91285ec724393336cdcf7b4ca652b40767ebcad1bae522c37"
        )
        record = dict(json.loads(raw)["ball"], bounds=["0", ".003"], rate=str(A), reserve=str(REL))
        rate = A
    elif case == "annulus":
        record = dict(data, bounds=[".003", ".006"], grouped_contrasts=True, reserve=str(REL))
        rate = A
    else:
        assert case == "endpoint"
        witness = data["witness"]
        schedule = []
        for u, c in witness["schedule"]:
            extra = -40 if u == 165 else -20 if u in (45, 55, 65) else 150
            schedule.append([u, str(min(Q(".995"), Q(c) + Q(extra, 10000)))])
        witness = dict(witness, schedule=schedule, tau=".65104558")
        record = dict(
            data,
            witness=witness,
            rate=str(B),
            width=480,
            density=1100,
            tail=".0007291183",
            reserve=".010",
        )
        rate = B
    lo, hi, sector, reserve = ms.band.evaluate_inner((record, rate))
    assert sector == (0, 1)
    assert (lo, hi) == tuple(map(Q, record["bounds"]))
    print("verified", case, lo, hi, reserve, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--cover-only", action="store_true", help="assume the new continuum bounds")
    args = parser.parse_args()
    endpoint_comparisons()
    with ProcessPoolExecutor(args.workers) as pool:
        jobs = []
        if not args.cover_only:
            jobs.extend(pool.submit(inner, case) for case in ("ball", "annulus", "endpoint"))
            jobs.extend(pool.submit(verify_right, p) for p in right_packets())
        cover(*bank())
        for job in jobs:
            job.result()
    print("Verified through", B, flush=True)
