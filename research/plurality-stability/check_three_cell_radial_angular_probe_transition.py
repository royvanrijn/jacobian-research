"""Directed endpoint reserves and chords with changing physical probes."""

import argparse
import json
import lzma
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

from flint import arb, arb_mat, ctx

import check_three_cell_radial_angular_price_inner as inner
from check_three_cell_radial_angular_prices import (
    DIRECTION_835, DIRECTION_850, FIRST, enclose, laguerre_gram,
    positive_pivots, verify_quantile_caps,
)
from check_three_cell_sharp_angular_diagonal import sharp_gram, sharp_rows
from check_three_cell_radial_angular_price_band import certify_price, verify_tree


RECEIPT = Path(__file__).with_name("three_cell_radial_angular_price_annuli.json.xz")
PROBES = {
    "835": (Fraction(".835"), DIRECTION_835, (Fraction(".2854"), Fraction(".2369"))),
    "850": (Fraction(".85"), DIRECTION_850, (Fraction(".2905"), Fraction(".23"))),
}
ENDPOINTS = (
    (".825", "835", ".031", ".000006"),
    (".83", "835", ".034", ".0000119"),
    (".835", "835", ".034", ".0000083"),
)



def probe_vector(direction, degree, endpoint_rate, rate):
    padded = [*direction, *([0] * (degree - len(direction)))]
    return arb_mat([
        [enclose(Fraction(q, 2**24) * (rate / endpoint_rate)**j)]
        for j, q in enumerate(padded, 1)
    ])


def overlap(gram, left, right, c, tau, target):
    g_ll = (left.transpose() * gram * left)[0, 0]
    g_lr = (left.transpose() * gram * right)[0, 0]
    g_rr = (right.transpose() * gram * right)[0, 0]
    assert g_rr > 0
    projection = g_lr / g_rr
    residual = g_ll - g_lr * g_lr / g_rr
    assert residual > 0
    excess_budget = enclose(tau / (1 - c)) - 1 / g_rr
    assert excess_budget > 0
    ratio = projection - (residual * excess_budget).sqrt()
    assert ratio > enclose(target)
    return ratio.lower()


def left_endpoint_local_rates():
    path = Path(inner.__file__).with_name("three_cell_radial_angular_price_inner_high.json")
    cases = json.loads(path.read_text())
    for lo, hi, reserve, case in [
        (Fraction(4, 5), Fraction(41, 50), Fraction(139, 1000), cases[0]),
        (Fraction(41, 50), Fraction(167, 200), Fraction(156, 1000), cases[1]),
    ]:
        inner.load_case(lo, hi, case)
        left = enclose(hi - Fraction(1, 1000))
        right = enclose(hi)
        upper = inner.run_test(left, right, enclose(Fraction(3, 200)), 300)
        assert upper < -enclose(reserve)


def verify_chord(lo, hi, cap, left_reserve, right_reserve):
    rate = enclose(hi)
    # Omit the nonnegative contribution of f''(r/2), which enters
    # S''(T) with a minus sign. The remaining upper bound increases in r.
    d = 1 - rate**2
    curvature = 3 / (4 * arb.pi()**2) * (
        2 / d + 2 * rate * (-rate).acos() / (d * d.sqrt())
    )
    assert curvature < enclose(cap)
    charge = enclose(cap * (hi - lo)**2 / 2)
    threshold = (enclose(left_reserve).sqrt() + enclose(right_reserve).sqrt())**2
    assert threshold > charge
    print("chord",lo,hi,"curvature",curvature.upper(),"surplus",(threshold-charge).lower(),
          flush=True)



def verify_intermediate_reserves():
    directory = Path(inner.__file__).parent
    records = json.loads((directory / "three_cell_radial_angular_price_inner_high.json").read_text())
    inner.load_case(Fraction(41, 50), Fraction(167, 200), records[1])
    rows = (
        (".825", ".015", ".021", "1",   ".000006"),
        (".825", ".021", ".030", ".70", ".000006"),
        (".825", ".030", ".031", ".70", ".000006"),
        (".830", ".015", ".022", "1",   ".0000119"),
        (".830", ".022", ".032", ".72", ".0000119"),
        (".830", ".032", ".034", ".72", ".0000119"),
        (".835", ".015", ".026", "1",   ".0000083"),
        (".835", ".026", ".038", ".72", ".0000083"),
    )
    for endpoint, lower, upper, scale, reserve in rows:
        rate, lo, hi, k, deficit = map(Fraction, (endpoint, lower, upper, scale, reserve))
        rho = enclose(rate)
        coefficient = inner.run_test(rho, rho, enclose(hi * k), 250)
        k_ball = enclose(k)
        scaled_upper = (
            inner.TAU - k_ball * inner.GAMMA
            + k_ball * k_ball * (coefficient + inner.GAMMA - inner.TAU)
        ).upper()
        assert scaled_upper < 0, (rate, hi, scaled_upper)
        actual = (-scaled_upper * enclose(lo * lo)).lower()
        assert actual > enclose(deficit), (rate, lo, hi, actual)
        print("D835",rate,lo,hi,"scale",k,"relative upper",scaled_upper,
              "absolute reserve lower",actual,flush=True)


def verify_annular_gram(rate, degree, vector, tau, weights, tail_cap, fine):
    assert weights[0][0] == 0
    assert all(lo < hi for (lo, _), (hi, _) in zip(weights, weights[1:]))
    assert all(tail_cap < c <= 1 for _, c in weights)
    base = sharp_rows(rate, fine)
    _, tail = sharp_gram(base, rate, degree)
    assert tail < enclose(tail_cap)
    weighted = []
    for left, right, coefficient, near_origin in base:
        for i, (start, c) in enumerate(weights):
            lo = max(left, start)
            next_start = weights[i + 1][0] if i + 1 < len(weights) else None
            stops = [stop for stop in (right, next_start) if stop is not None]
            hi = min(stops) if stops else None
            if hi is None or lo < hi:
                weighted.append((lo, hi, coefficient * enclose(c - tail_cap), near_origin))
    gram, _ = sharp_gram(weighted, rate, degree)
    precision = arb_mat([[int(i == j) for j in range(degree)] for i in range(degree)])
    precision -= enclose(tau) * vector * vector.transpose()
    positive_pivots(precision)
    return positive_pivots(precision.inv() - gram)


def verify_endpoint(record, expected, edges, workers):
    r, probe, local_radius, deficit = expected
    rate, tau, tail = (Fraction(record[k]) for k in ("rate", "tau", "tail"))
    radius, reserve = Fraction(local_radius), Fraction(deficit)
    assert rate == Fraction(r) and record["probe"] == probe
    assert Fraction(record["radius"]) == radius and Fraction(record["reserve"]) == reserve
    assert 0 < tau < 1 and tail > 0
    degree = record["degree"]
    probe_rate, direction, caps = PROBES[probe]
    assert len(direction) <= degree
    vector = probe_vector(direction, degree, rate, probe_rate)
    schedules = [tuple((Fraction(t), Fraction(c)) for t, c in table)
                 for table in record["radial_rows"]]
    fine = record["fine"]
    pivots = [verify_annular_gram(rate, degree, vector, tau, schedule, tail, fine)
              for schedule in schedules]
    prices = record["prices"]
    needed = sorted({str(idx) for _, idx in record["accepted"]})
    jobs = []
    for idx in needed:
        price = prices[idx]
        args = (rate, rate, edges, idx, price, schedules[price["row"]],
                Fraction(1), True, fine, (probe_rate, direction))
        if "resolution" in price:
            args += (tuple(price["resolution"]),)
        jobs.append(args)
    if workers == 1:
        bounds = dict(map(certify_price, jobs))
    else:
        with ProcessPoolExecutor(workers) as pool:
            bounds = dict(pool.map(certify_price, jobs))
    bound = verify_tree(record, prices, bounds, tau, radius, caps)
    assert bound < -reserve, (rate, bound, reserve)
    print("endpoint", rate, "margin", float(-bound),
          "radial pivot", float(min(pivots)), "outer leaves", len(record["accepted"]),
          "local leaves", len(record["local"]), flush=True)


def verify_connected_chords():
    lo, hi = Fraction(".82"), Fraction(".835")
    scale = Fraction(9, 16) * lo**2 / (1 - lo**2)
    gram = laguerre_gram(24, hi, scale)
    left = probe_vector(FIRST, 24, hi, Fraction(".8"))
    right = probe_vector(DIRECTION_835, 24, hi, hi)
    ratio = Fraction(".62")
    gamma = overlap(gram, left, right, Fraction(".866"), Fraction(".681"), ratio)
    print("FIRST to DIRECTION_835 ratio", gamma, flush=True)
    left_reserve = Fraction(".0000108")
    assert Fraction(".139") * (ratio * Fraction(".015"))**2 > left_reserve
    verify_chord(lo, Fraction(".825"), Fraction("2.25"), left_reserve, Fraction(".000006"))
    verify_chord(Fraction(".825"), Fraction(".83"), Fraction("2.5"),
                 Fraction(".000006"), Fraction(".0000119"))
    verify_chord(Fraction(".83"), hi, Fraction("2.5"),
                 Fraction(".0000119"), Fraction(".0000083"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    with lzma.open(RECEIPT, "rt") as source:
        data = json.load(source)
    edges = tuple(map(Fraction, data["edges"]))
    assert edges[0] == 1 and edges[-1] == 0
    assert all(a > b for a, b in zip(edges, edges[1:]))
    assert len(data["endpoints"]) == len(ENDPOINTS)
    ctx.prec = 384
    verify_quantile_caps(DIRECTION_835, Fraction(".835"),
                         Fraction(143, 500), Fraction(253, 500),
                         *PROBES["835"][2])
    for record, expected in zip(data["endpoints"], ENDPOINTS):
        ctx.prec = 384
        verify_endpoint(record, expected, edges, args.workers)
    ctx.prec = 384
    verify_connected_chords()
    ctx.prec = 140
    left_endpoint_local_rates()
    verify_intermediate_reserves()


if __name__ == "__main__":
    main()
