"""Directed D900 inner and small-moment comparison near 111/125."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
from pathlib import Path

from flint import arb, arb_mat, ctx

import check_three_cell_radial_angular_price_inner as inner
from check_three_cell_d875_inner_08825 import require_cover
from check_three_cell_radial_angular_prices import enclose, positive_pivots
from check_three_cell_radial_angular_probe_transition import probe_vector, verify_annular_gram
from check_three_cell_sharp_angular_diagonal import sharp_gram, sharp_rows, WITNESSES
from check_three_cell_scaled_hermite_chord import simplex_terms


INPUT = Path(__file__).with_name("three_cell_d900_inner_0888.json")
PROBE = Q(9, 10)
RATE = Q(111, 125)
FAR = Q(".0259")
BALL_LEFT = Q(".88725")
NEAR = Q(".008")
LEFT = Q(".884")
MIDDLE = Q(".886")
JOIN = FAR
JOIN_TAIL = Q(".000145")


def probe():
    item, = (item for item in json.loads(WITNESSES.read_text())["point_rank_one"]
             if Q(item["rate"]) == PROBE)
    return tuple(item["direction"])



def verify_band(job):
    direction, record = job
    ctx.prec = 384
    row_rate, upper_rate = map(Q, (record["row_rate"], record["upper_rate"]))
    assert Q(".884") <= row_rate <= upper_rate <= RATE
    witness = record["witness"]
    c, tau = map(Q, (witness["c"], witness["tau"]))
    assert 0 < c < 1 and tau > 0
    tail = Q(record["tail"])
    radius = Q(record["radius"])
    assert radius > 0
    lower_radius = None
    if "lower_radius" in record:
        lower_radius = Q(record["lower_radius"])
        assert 0 < lower_radius < radius
    row = sharp_rows(row_rate, fine=True)
    vector = probe_vector(direction, 48, upper_rate, PROBE)
    if "schedule" in witness:
        schedule = [(Q(n,100)**2, Q(v)) for n,v in witness["schedule"]]
        verify_annular_gram(upper_rate,48,vector,tau,schedule,tail,True,row_rate=row_rate)
    else:
        gram, error = sharp_gram(row, upper_rate, 48)
        assert error < enclose(tail) < enclose(c)
        precision = arb_mat([[int(i == j) for j in range(48)] for i in range(48)])
        precision -= enclose(tau)*vector*vector.transpose()
        positive_pivots(precision)
        positive_pivots(enclose(c-tail)*precision.inv()-gram)
    inner.configure_width_grid(record["width"], Q(7, 200), diagonal_degrees=56)
    inner.load_case(row_rate, upper_rate, witness, probe=(direction, PROBE),
                    radial_row=row, signed_remainder=True)
    intervals = []
    for bounds in record["panels"]:
        lo, hi, reserve = map(Q, bounds)
        assert row_rate <= lo < hi <= upper_rate and reserve > 0
        value = inner.run_test(enclose(lo), enclose(hi), enclose(radius), record["density"],
                               None if lower_radius is None else enclose(lower_radius))
        assert value < -enclose(reserve), (lo, hi, str(value))
        intervals.append((lo, hi))
    return lower_radius, radius, intervals

def verify_point(job):
    direction, at, tail, record = job
    ctx.prec = 384
    row = sharp_rows(at, fine=True)
    witness = record["witness"]
    schedule = [(Q(n, 100)**2, Q(c)) for n, c in witness["schedule"]]
    tau = Q(witness["tau"])
    assert 0 < tau < 1
    vector = probe_vector(direction, 48, at, PROBE)
    positive = verify_annular_gram(at, 48, vector, tau, schedule, tail, True)
    inner.configure_width_grid(record["width"], Q(7, 200), diagonal_degrees=56)
    inner.load_case(at, at, witness, probe=(direction, PROBE),
                    radial_row=row, signed_remainder=True)
    lo, hi = map(Q, record["bounds"])
    assert 0 < lo < hi
    rate = enclose(at)
    value = inner.run_test(rate, rate, enclose(hi), record["density"], enclose(lo))
    reserve = Q(record["reserve"])
    assert reserve > 0 and value < -enclose(reserve), (lo, hi, str(value))
    print("strict D900 annulus", at, lo, hi, reserve, str(positive.lower()), flush=True)
    return at, lo, hi, reserve


def verify_adverse_width_bounds(direction):
    """Bound the two radial moments entering the Hermite floors."""
    row = sharp_rows(LEFT, fine=True)
    gram, error = sharp_gram(row, RATE, 48)
    c, tau, tail = Q(".89891"), Q(".64"), Q(".000132571")
    assert error < enclose(tail)
    p = probe_vector(direction, 48, RATE, PROBE)
    precision = arb_mat([[int(i == j) for j in range(48)] for i in range(48)])
    precision -= enclose(tau)*p*p.transpose()
    positive_pivots(precision)
    positive_pivots(enclose(c-tail)*precision.inv()-gram)

    cutoff = Q(25, 2)
    for lower, upper, diagonal, origin in row:
        if lower >= cutoff:
            break
        top = cutoff if upper is None else min(upper, cutoff)
        ratio = (arb(2).sqrt() if origin else enclose(2*top).sqrt()) / diagonal
        assert ratio*enclose(tau/(1-c)) < 35
    x = enclose(cutoff)
    assert 2*arb(2).sqrt()/3*x.gamma_upper(enclose(Q(3, 2))) < enclose(Q(".000013"))
    assert 2*(1+x)*(-x).exp()/3 < enclose(Q(".000034"))
    pi = arb.pi()
    assert 9/(8*pi) > enclose(Q(".35809"))
    assert 9/(16*pi*pi) > enclose(Q(".05699"))
    assert (3*pi/8).sqrt() < enclose(Q("1.086"))
    assert arb(3).sqrt()/2 < enclose(Q(".867"))


def logarithmic_curvature(left, right, radius):
    w1 = max(Q(0), Q(".35809")-Q("1.086")*(35*radius**2+Q(".000013")))
    w2 = max(Q(0), Q(".05699")-Q(".867")*(Q("87.5")*radius**2+Q(".000034")))
    curvature = arb(0)
    for j in range(64):
        rate = enclose(left+(right-left)*j/64).union(
            enclose(left+(right-left)*(j+1)/64))
        value, slope, second = simplex_terms(rate)
        local = (
            rate**2*second-9*rate*slope+25*value
            -16*enclose(w1)*rate-9*enclose(w2)*rate**2
        )/rate**5
        curvature = max(curvature, local.upper())
    return curvature


def joint_logarithmic_curvature(left, right, radius, row=None):
    """Bound the transformed deficit curvature with three shared Hermite charges."""
    assert LEFT <= left < right <= RATE and radius >= 0
    if row is None:
        row = sharp_rows(LEFT, fine=True)
    pi = arb.pi()
    weights = (9/(8*pi), 9/(16*pi*pi), 9/(64*pi))
    loss = ((3*pi/8).sqrt(), arb(3).sqrt()/2, (3*pi).sqrt()/8)
    radial_cut = Q(29, 4)
    t = enclose(radial_cut)
    tail_r = 2*arb(2).sqrt()/3*t.gamma_upper(enclose(Q(3, 2)))
    tail_t = 2*(1+t)*(-t).exp()/3
    radial_budget = enclose(Q(".64")/(1-Q(".89891"))*radius**2)
    result = arb(0)
    for j in range(64):
        rate = enclose(left+(right-left)*j/64).union(
            enclose(left+(right-left)*(j+1)/64))
        powers = (9*rate, 4*rate**2, rate**3)
        f1, f2, f3 = (x*y for x, y in zip(powers, loss, strict=True))
        ratio = arb(0)
        for lower, upper, diagonal, origin in row:
            if lower >= radial_cut:
                break
            cap = radial_cut if upper is None else min(upper, radial_cut)
            core = enclose(max(Q(0), 4-2*lower))
            if origin:
                local = arb(2).sqrt()*(f1+f2*enclose(cap/2).sqrt()+f3*core)/diagonal
            else:
                radius_cap = enclose(2*cap).sqrt()
                local = (f1*radius_cap+f2*enclose(cap)+f3*core*radius_cap)/diagonal
            ratio = max(ratio, local.upper())
        joint_loss = ratio*radial_budget+f1*tail_r+f2*tail_t
        value, slope, second = simplex_terms(rate)
        curvature = (rate**2*second-7*rate*slope+16*value
                     -sum(x*y for x,y in zip(powers, weights, strict=True))
                     +joint_loss)/rate**4
        result = max(result, curvature.upper())
    return result


def verify_join(direction, intervals):
    ctx.prec = 384
    verify_adverse_width_bounds(direction)
    def endpoint_reserve(rate, low, high):
        return max(low**2*reserve for at, lo, hi, reserve in intervals
                   if at == rate and lo <= low < high <= hi)
    for left, right in ((LEFT, MIDDLE), (MIDDLE, RATE)):
        cuts = sorted({NEAR, JOIN} | {
            x for at, lo, hi, _ in intervals for x in (lo, hi)
            if at in (left, right) and NEAR < x < JOIN})
        width = (enclose(right)/enclose(left)).log()
        margin = arb(1)
        for low, high in zip(cuts[:-1], cuts[1:], strict=True):
            left_reserve = endpoint_reserve(left, low, high)
            right_reserve = endpoint_reserve(right, low, high)
            paid = (enclose(left_reserve/left**5).sqrt()
                    +enclose(right_reserve/right**5).sqrt())**2
            debit = logarithmic_curvature(left, right, high)*width**2/2
            margin = min(margin, (paid-debit).lower())
            assert margin > 0, (left, right, low, high, margin)
        print("D900 logarithmic chord", left, right, NEAR, JOIN,
              "reserve above curvature", margin, flush=True)


def verify_joint_curvature_examples():
    width = (enclose(RATE)/enclose(LEFT)).log()
    for radius, no_left, left_paid in (
        (".027", ".000017986", ".000001974"),
        (".032", ".000019112", ".000002358"),
        (".038", ".000020715", ".000002942"),
    ):
        charge = joint_logarithmic_curvature(LEFT, RATE, Q(radius))*width**2/2
        for left, right in ((Q(0), Q(no_left)), (Q(".0000079"), Q(left_paid))):
            paid = (enclose(left/LEFT**4).sqrt()+enclose(right/RATE**4).sqrt())**2
            assert paid > charge
    print("D900 joint three-degree exterior chord examples verified", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    record = json.loads(INPUT.read_text())
    direction = probe()

    band_inputs = [record["ball"], *record["early_ball"], *record.get("collar",[])]
    band_jobs = [(direction, data) for data in band_inputs]
    if args.workers==1:
        bands=list(map(verify_band,band_jobs))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            bands=list(pool.map(verify_band,band_jobs))
    small=[interval for lower,radius,intervals in bands
           if lower is None and radius >= Q(".006") for interval in intervals]
    late=[interval for lower,radius,intervals in bands
          if lower is None and radius >= NEAR for interval in intervals]
    require_cover(Q(".884"), RATE, small)
    require_cover(BALL_LEFT, RATE, late)
    print("strict D900 small moment bands", Q(".884"), RATE, Q(".006"),
          "and", BALL_LEFT,RATE,NEAR,flush=True)
    collar = [interval for lower, radius, intervals in bands
              if lower is not None and lower <= Q(".006") and radius >= NEAR
              for interval in intervals]
    require_cover(LEFT, RATE, late+collar)
    print("strict D900 full inner ball", LEFT, RATE, NEAR, flush=True)
    endpoint = record["endpoint"]
    assert Q(endpoint["rate"]) == RATE and Q(endpoint["radius"]) == FAR
    tail = Q(endpoint["tail"])
    jobs = [(direction, RATE, tail, cell) for cell in endpoint["cells"]]
    for key, at in ((".884", LEFT), (".886", MIDDLE)):
        jobs += [(direction, at, JOIN_TAIL, cell) for cell in record["join"][key]]
    if args.workers == 1:
        intervals = list(map(verify_point, jobs))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            intervals = list(pool.map(verify_point, jobs))
    require_cover(NEAR, FAR, [(lo, hi) for at, lo, hi, _ in intervals if at == RATE])
    print("strict D900 endpoint inner comparison", RATE, FAR, flush=True)
    verify_join(direction, intervals)
    verify_joint_curvature_examples()


if __name__ == "__main__":
    main()
