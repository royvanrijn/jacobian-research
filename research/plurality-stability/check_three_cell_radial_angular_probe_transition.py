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
    positive_pivots, verify, verify_quantile_caps,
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
    (".84", "850", ".025", ".0000094"),
    (".845", "850", ".023", ".0000094"),
    (".85", "850", ".0293", ".0000094"),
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


def verify_d850_intermediate_reserves():
    directory = Path(inner.__file__).parent
    records = json.loads((directory / "three_cell_radial_angular_price_inner_high.json").read_text())
    lower, upper = Fraction(".835"), Fraction(".85")
    scale = Fraction(9, 16) * lower**2 / (1 - lower**2)
    # Rate, radial c, tau, finite Gram coefficient, balance price,
    # then contiguous (lower moment, upper moment, price scale, two-sided clip) bins.
    cases = (
        (".840", ".875", ".68", ".8746", ".195149", (
            (".008", ".011", "1", False), (".011", ".013", "1", False),
            (".013", ".016", ".80", False), (".016", ".018", ".76", False),
            (".018", ".020", ".73", False), (".020", ".0215", ".75", False),
            (".0215", ".023", ".73", True),
        )),
        (".840", ".890", ".65", ".8895", ".195149", (
            (".023", ".025", ".73", True),
        )),
        (".845", ".888", ".68", ".8875", ".195149", (
            (".008", ".012", "1", False), (".012", ".016", ".85", False),
            (".016", ".020", ".78", False), (".020", ".023", ".75", False),
        )),
        (".850", ".906", ".68", ".9055", ".195149", (
            (".008", ".012", "1", False), (".012", ".014", "1", False),
            (".014", ".019", ".85", False), (".019", ".023", ".78", False),
            (".023", ".025", ".76", True), (".025", ".027", ".75", True),
        )),
        (".850", ".902", ".682", ".9015", ".315149", (
            (".027", ".0293", ".76", True),
        )),
    )
    covered = {}
    for rate, total, rank, finite, balance, ranges in cases:
        endpoint, c, tau, k = map(Fraction, (rate, total, rank, finite))
        ctx.prec = 384
        gram = laguerre_gram(32, endpoint, scale)
        verify(gram, [(tau, DIRECTION_850)], k, c, endpoint, upper)
        ctx.prec = 140
        case = dict(records[2], c=total, tau=rank, xi=balance)
        inner.load_case(lower, upper, case)
        previous = covered.get(endpoint, Fraction(".008"))
        for low, high, pressure, clip in ranges:
            a, b, price_scale = map(Fraction, (low, high, pressure))
            assert a == previous and b > a
            previous = b
            rho = enclose(endpoint)
            lower_radius = enclose(a * price_scale) if clip else None
            coefficient = inner.run_test(rho, rho, enclose(b * price_scale), 250,
                                         lower_radius=lower_radius)
            kk = enclose(price_scale)
            bound = (inner.TAU - kk * inner.GAMMA
                      + kk * kk * (coefficient + inner.GAMMA - inner.TAU)).upper()
            assert bound < 0, (rate, low, high, bound)
            reserve = (-bound * enclose(a * a)).lower()
            assert reserve > enclose(Fraction(".0000094")), (rate, low, high, reserve)
            print("D850", rate, a, b, "scale", price_scale, "absolute reserve lower", reserve,
                  flush=True)
        covered[endpoint] = previous
    assert covered == {Fraction(rate): Fraction(radius)
                       for rate, probe, radius, _ in ENDPOINTS if probe == "850"}


def verify_annular_gram(rate, degree, vector, tau, weights, tail_cap, fine,
                        additional_penalties=(), row_rate=None):
    assert weights[0][0] == 0
    assert all(lo < hi for (lo, _), (hi, _) in zip(weights, weights[1:]))
    assert all(tail_cap < c <= 1 for _, c in weights)
    row_rate = rate if row_rate is None else row_rate
    assert row_rate <= rate
    base = sharp_rows(row_rate, fine)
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
    for penalty, probe in additional_penalties:
        assert penalty >= 0
        precision -= enclose(penalty) * probe * probe.transpose()
    positive_pivots(precision)
    return positive_pivots(precision.inv() - gram)



def evaluate_price(job):
    secant, args = job
    if secant:
        from check_three_cell_radial_angular_price_secants import certify_price as certify_secant
        return certify_secant(args)
    return certify_price(args)


def verify_endpoint(record, expected, edges, workers, physical_probe=None, extra_covers=()):
    r, probe, local_radius, deficit = expected
    rate, tau, tail = (Fraction(record[k]) for k in ("rate", "tau", "tail"))
    radius, reserve = Fraction(local_radius), Fraction(deficit)
    assert rate == Fraction(r) and record["probe"] == probe
    assert Fraction(record["radius"]) == radius and Fraction(record["reserve"]) == reserve
    assert 0 < tau < 1 and tail > 0
    degree = record["degree"]
    probe_rate, direction, caps = PROBES[probe] if physical_probe is None else physical_probe
    assert len(direction) <= degree
    vector = probe_vector(direction, degree, rate, probe_rate)
    schedules = [tuple((Fraction(t), Fraction(c)) for t, c in table)
                 for table in record["radial_rows"]]
    fine = record["fine"]
    pivots = [verify_annular_gram(rate, degree, vector, tau, schedule, tail, fine)
              for schedule in schedules]
    prices = record["prices"]
    covers = ((record, radius, reserve), *extra_covers)
    needed = sorted({str(idx) for cover, _, _ in covers for _, idx in cover["accepted"]})
    jobs = []
    for idx in needed:
        price = prices[idx]
        args = (rate, rate, edges, idx, price, schedules[price["row"]],
                Fraction(1), True, fine, (probe_rate, direction))
        resolution = price.get("resolution")
        secant = bool(resolution and resolution[0] == "secant")
        if resolution is not None:
            args += (tuple(resolution[1] if secant else resolution),)
        jobs.append((secant, args))
    if workers == 1:
        bounds = dict(map(evaluate_price, jobs))
    else:
        with ProcessPoolExecutor(workers) as pool:
            bounds = dict(pool.map(evaluate_price, jobs))
    for cover, radius, reserve in covers:
        bound = verify_tree(cover, prices, bounds, tau, radius, caps)
        assert bound < -reserve, (rate, radius, bound, reserve)
        print("endpoint", rate, "radius", radius, "margin", float(-bound),
              "radial pivot", float(min(pivots)), "outer leaves", len(cover["accepted"]),
              "local leaves", len(cover["local"]), flush=True)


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
    lo, hi = Fraction(".835"), Fraction(".85")
    degree = 32
    gram, tail = sharp_gram(sharp_rows(lo), hi, degree)
    left = probe_vector(DIRECTION_835, degree, hi, lo)
    right = probe_vector(DIRECTION_850, degree, hi, hi)
    c, tau, finite = Fraction(".833"), Fraction(".67"), Fraction(".8325")
    precision = arb_mat([[int(i == j) for j in range(degree)] for i in range(degree)])
    precision -= enclose(tau) * right * right.transpose()
    positive_pivots(precision)
    positive_pivots(enclose(finite) * precision.inv() - gram)
    assert enclose(finite) + tail < enclose(c)
    ratio = Fraction(".844")
    gamma = overlap(gram, left, right, c, tau, ratio)
    print("DIRECTION_835 to DIRECTION_850 ratio", gamma, flush=True)
    left_reserve, right_reserve = Fraction(".000007"), Fraction(".0000094")
    assert Fraction(".156") * (ratio * Fraction(".008"))**2 > left_reserve
    verify_chord(lo, Fraction(".84"), Fraction("2.57"), left_reserve, right_reserve)
    verify_chord(Fraction(".84"), Fraction(".845"), Fraction("2.84"), right_reserve, right_reserve)
    verify_chord(Fraction(".845"), hi, Fraction("2.84"), right_reserve, right_reserve)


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
    verify_quantile_caps(DIRECTION_850, Fraction(".85"), Fraction(".251"),
                         Fraction(".525"), *PROBES["850"][2])
    for record, expected in zip(data["endpoints"], ENDPOINTS):
        ctx.prec = 384
        verify_endpoint(record, expected, edges, args.workers)
    ctx.prec = 384
    verify_connected_chords()
    ctx.prec = 140
    left_endpoint_local_rates()
    verify_intermediate_reserves()
    verify_d850_intermediate_reserves()


if __name__ == "__main__":
    main()
