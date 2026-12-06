"""Directed common-price cover of physical D900 head regions through .920."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from fractions import Fraction as Q
from itertools import combinations, product
import json
import lzma
from math import factorial
from pathlib import Path

from flint import arb, arb_mat, ctx

from check_three_cell_d900_adaptive_pilot_price_0920 import (
    CAP, INTERCEPT, N, R, SCHUR_PENALTY, SOURCE, radial_completion, weighted_rows,
)
from check_three_cell_d900_corner_head_support import bound
from check_three_cell_d900_joint_moment_0920 import directions
from check_three_cell_d900_positive_radial_residual_0920 import weighted_mass
from check_three_cell_radial_angular_price_band import SCALE
from check_three_cell_radial_angular_price_secants import certify_price
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_radial_residual_price import laguerre_values
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord
from check_three_cell_sharp_angular_diagonal import sharp_rows


RECEIPT = Path(__file__).with_name("three_cell_d900_adaptive_price_cover_0920.json.xz")
FIRST = ((Q(".208"), Q(".229")), (Q(".106"), Q(".125")))
LEFT = Q(".000607")
RIGHT = Q(".000300")
RESOLUTION = (252, 480, 198, 186, 18)
STEP = Q(".004")
REGIONS = {
    "upper-strip": (("0", ".184"), (".056", ".140")),
    "middle-strip": (("0", ".120"), (".028", ".056")),
    "lower-strip": (("0", ".072"), (".008", ".028")),
    "complete-lower-strip": (("0", ".184"), (".008", ".056")),
    "southern-strip": (("0", ".184"), ("-.036", "0")),
    "zero-crossing-strip": ((".004", ".184"), ("0", ".008")),
    "notch": (("0", ".004"), ("0", ".008")),
}

REGIONS.update({
    f"southroot{i}": box
    for i, box in enumerate(product(
        (("0", ".092"), (".092", ".184")),
        (("-.160", "-.100"), ("-.100", "-.060"), ("-.060", "-.036")),
    ))
})


def read(path):
    with lzma.open(path, "rt") as source:
        return json.load(source)


def matrix(rows):
    return arb_mat([[enclose(Q(v)) for v in row] for row in rows])


def upper_price(data):
    price, _, schedule, edges, completion, _ = radial_completion(deepcopy(data), penalty=3)
    args = (R, R, edges, 0, price, schedule, Q(1), True, True,
            (Q(1), directions()), RESOLUTION)
    _, upper = certify_price(args, radial_residual=completion)
    assert upper < Q(data["intercept"]), (data["name"], float(upper))
    print("verified intercept", data["name"], data["intercept"], flush=True)


def radial_data(packets, source, pairs):
    edges = tuple(map(Q, source["survival_edges"]))
    schedule = tuple(tuple(map(Q, row)) for row in source["row_schedule"])
    ends = [-enclose(edge).log() for edge in edges[:-1]]
    rows = weighted_rows(sharp_rows(R, True), schedule, CAP)
    mass = [
        sum(weighted_mass(a, b, enclose(lo), None if hi is None else enclose(hi), near) * coef
            for lo, hi, coef, near in rows)
        for a, b in zip(ends, ends[1:] + [None], strict=True)
    ]
    values = [laguerre_values(x, N) for x in ends]
    primitives = [
        tuple(enclose(edge) * (polynomials[j - 1] - polynomials[j]) for j in range(1, N + 1))
        for edge, polynomials in zip(edges[:-1], values, strict=True)
    ]
    primitives.append((arb(0),) * N)
    transform = arb_mat([
        [b - a for a, b in zip(left, right, strict=True)]
        for left, right in zip(primitives[:-1], primitives[1:], strict=True)
    ]).transpose()
    head = matrix(directions())
    theta = matrix(SCHUR_PENALTY)
    templates = []
    moments = []
    heads = []
    transported = []
    for p in packets:
        g = matrix(p["radial_template"])
        m = transform * g
        beta = head * m
        difference = theta - matrix(p["theta"])
        shift = difference * beta
        eta = matrix([[Q(a, SCALE) for a in row] for row in p["price"]["eta"]])
        intercept = enclose(Q(p["intercept"]))
        intercept += sum(beta[j, i] * shift[j, i] for j, i in product(range(2), range(3)))
        transported.append((intercept, eta - 2 * shift))
        templates.append(g)
        moments.append(m)
        heads.append(beta)

    # A transported moment can straddle zero. Interval multiplication keeps
    # its square enclosed even when the general power operation is indeterminate.
    radial = {}
    factors = [enclose(R**(2 * j)) for j in range(1, N + 1)]
    for i, j in pairs:
        g = templates[i] - templates[j]
        m = moments[i] - moments[j]
        beta = heads[i] - heads[j]
        shift = theta * beta
        norm = sum(w * sum(g[k, label] * g[k, label] for label in range(3)) for k, w in enumerate(mass))
        norm -= sum(f * sum(m[k, label] * m[k, label] for label in range(3)) for k, f in enumerate(factors))
        norm += sum(beta[k, label] * shift[k, label] for k, label in product(range(2), range(3)))
        radial[i, j] = max(arb(0), norm.lower())
    return transported, radial, ends


def add_angular_norms(packets, bounds, ends):
    d = 1 - R * R
    times = [x / enclose(d) for x in ends]
    pieces = []
    for n in range(1, RESOLUTION[3] + 1):
        shape = 1 + arb(n) / 2
        gamma = shape.gamma()
        endpoints = [t.gamma_upper(shape) / gamma for t in times] + [arb(0)]
        weights = [a - b for a, b in zip(endpoints[:-1], endpoints[1:], strict=True)]
        pieces.append((weights, 2 * enclose(d * R**n) * gamma**2))

    for m in range(1, RESOLUTION[4] + 1):
        templates = [
            matrix([[Q(a, SCALE) for a in row] for row in p["price"]["probes"][m - 1]])
            for p in packets
        ]
        mass = [arb(0) for _ in ends]
        norm = 1 / (m * arb.pi())**2
        weights, factors = [], []
        for n in range(m, RESOLUTION[3] + 1, 2):
            w, lead = pieces[n - 1]
            coefficient = norm * lead / (factorial((n - m) // 2) * factorial((n + m) // 2))
            weights.append(w)
            factors.append(coefficient)
            mass = [a + coefficient * b for a, b in zip(mass, w, strict=True)]
        weights = arb_mat(weights)
        means = [weights * p for p in templates]
        for i, j in bounds:
            u, v = templates[i] - templates[j], means[i] - means[j]
            term = sum(w * sum(u[k, label] * u[k, label] for label in range(3)) for k, w in enumerate(mass))
            term -= sum(w * sum(v[k, label] * v[k, label] for label in range(3)) for k, w in enumerate(factors))
            bounds[i, j] += max(arb(0), term.lower())


def grid(lo, hi):
    lo, hi = Q(lo), Q(hi)
    assert 0 < (hi - lo) / STEP == int((hi - lo) / STEP)
    return [(x, x + STEP) for x in (lo + k * STEP for k in range(int((hi - lo) / STEP)))]


def head_support(row):
    ctx.prec = 320
    v, eta, xi = [tuple(map(Q, row[key])) for key in ("v", "eta", "xi")]
    assert v == (1, 0)
    x, y = FIRST
    corners = ((x[0], y[0]), (x[1], y[0]), (x[1], y[1]), (x[0], y[1]))
    upper, _ = bound(v, eta, xi, corners)
    assert upper < enclose(Q(".18334957"))
    southern, _ = bound(
        (Q(0), Q(-1)), (Q(0), Q(-4336653, 4194304)),
        (Q(-10787903, 16777216), Q(-10787903, 16777216), Q(0)), corners,
    )
    assert southern < enclose(Q(".159914654"))
    print("first rectangle supports x2 < .18334957 and y2 > -.159914654", flush=True)


def mixtures(region, count):
    if "single_price" in region:
        assert "mixed_witnesses" not in region and "witnesses" not in region
        i = region["single_price"]
        assert type(i) is int and 0 <= i < count
        yield ((i, Q(1)),)
        return
    if "mixed_witnesses" in region:
        assert "witnesses" not in region
        for items in region["mixed_witnesses"]:
            assert all(type(i) is int and 0 <= i < count and type(w) is int and w > 0
                       for i, w in items)
            indices = [i for i, _ in items]
            assert sorted(set(indices)) == indices and sum(w for _, w in items) == 1024
            yield tuple((i, Q(w, 1024)) for i, w in items)
    else:
        for i, j, numerator in region["witnesses"]:
            assert 0 <= i < count
            if j == -1:
                assert numerator == 0
                yield ((i, Q(1)),)
            else:
                assert i < j < count and 0 < numerator < 16
                t = Q(numerator, 16)
                yield ((i, 1 - t), (j, t))


def cover(regions, prices, pair_bounds):
    declared = {reg["name"]: tuple(tuple(map(Q, row)) for row in reg["box"]) for reg in regions}
    assert len(regions) == len(REGIONS)
    assert declared == {name: tuple(tuple(map(Q, row)) for row in box) for name, box in REGIONS.items()}
    theta = matrix(SCHUR_PENALTY)
    for region in regions:
        assert len(region["box"]) == 2 and all(len(row) == 2 for row in region["box"])
        if "single_price" in region:
            boxes = (declared[region["name"]],)
        else:
            boxes = tuple(product(*(grid(*axis) for axis in region["box"])))
        weights = tuple(mixtures(region, len(prices)))
        orders = region.get("permutations", [(0, 1, 2)] * len(weights))
        assert len(boxes) == len(weights) == len(orders) > 0
        assert all(sorted(order) == [0, 1, 2] for order in orders)
        worst = -arb(1)
        for (xb, yb), witness, order in zip(boxes, weights, orders, strict=True):
            C = sum(enclose(w) * prices[i][0] for i, w in witness)
            eta = sum((enclose(w) * prices[i][1] for i, w in witness), matrix(((0, 0, 0), (0, 0, 0))))
            C -= sum(enclose(w * v) * pair_bounds[i, j]
                     for (i, w), (j, v) in combinations(witness, 2))
            for x, y, u, v in product(*FIRST, xb, yb):
                b = matrix(((x, y - x, -y), (u, v - u, -v)))
                tb = theta * b
                upper = C + sum(b[k, label] * (eta[k, order[label]] + tb[k, label])
                                for k, label in product(range(2), range(3)))
                assert upper < enclose(-RIGHT), (region["name"], xb, yb, float(upper))
                worst = max(worst, upper.upper())
        assert worst < enclose(Q(region["upper"]))
        print(region["name"], region["box"], "endpoint upper", worst.str(12), flush=True)


    full = ((Q(0), Q(".184")), (Q("-.160"), Q(".140")))
    edges = [sorted({v for box in declared.values() for v in box[k]}) for k in range(2)]
    assert all((axis[0], axis[-1]) == extent for axis, extent in zip(edges, full, strict=True))
    for (a, b), (c, d) in product(*(zip(axis, axis[1:]) for axis in edges)):
        assert any(lo <= a <= b <= hi and low <= c <= d <= high
                   for (lo, hi), (low, high) in declared.values())
    print("exhaustive second-head rectangle [0,.184] × [-.160,.140]", flush=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=RECEIPT)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    source = read(SOURCE)
    data = read(args.input)
    packets = []
    for price in data["prices"]:
        assert set(price) == {"name", "price", "radial_template", "theta", "intercept"}
        packets.append({**source, **price})
    if data["use_pilot"]:
        packets.append({**source, "name": "pilot", "theta": ((10, 0), (0, 10)), "intercept": str(INTERCEPT)})
    assert tuple(source["resolution"]) == RESOLUTION
    if args.jobs == 1:
        for packet in packets:
            upper_price(packet)
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            list(pool.map(upper_price, packets))
    pairs = sorted({pair for region in data["regions"]
                    for witness in mixtures(region, len(packets))
                    for pair in combinations((i for i, _ in witness), 2)})
    ctx.prec = 500
    prices, norms, ends = radial_data(packets, source, pairs)
    add_angular_norms(packets, norms, ends)
    cover(data["regions"], prices, norms)
    head_support(data["head_support"])
    surplus = verify_d900_piecewise_chord(LEFT, RIGHT)
    assert surplus > Q(".000010777")
    print("uniform same-profile chord surplus", float(surplus), flush=True)


if __name__ == "__main__":
    main()
