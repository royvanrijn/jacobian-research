"""Directed adaptive-shell inner comparison through 353/400."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
from pathlib import Path

from flint import arb, ctx

import check_three_cell_radial_angular_price_inner as inner
from check_three_cell_radial_angular_d875_fourth import verify_radial
from check_three_cell_d875_exterior_0881 import END as LEFT, RIGHT_MARGIN
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_radial_angular_probe_transition import probe_vector, verify_annular_gram
from check_three_cell_scaled_hermite_chord import (
    verify_curvature, verify_quadratic_cap, verify_scaled_chord,
)
from check_three_cell_sharp_angular_diagonal import sharp_rows, WITNESSES


RIGHT = Q(".8825")
NEAR = Q(".008")
FAR = Q(".028")
LEFT_INNER = Q(".0212")
PROBE = Q(".875")
DIAGONAL_DEGREE = 56
RELATIVE_CURVATURE = Q(16270)
INPUT = Path(__file__).with_name("three_cell_d875_inner_08825.json")


def verify_ball(job):
    direction, record = job
    ctx.prec = 384
    a, b = map(Q, (record["row_rate"], record["upper_rate"]))
    witness = record["witness"]
    c, tau = map(Q, (witness["c"], witness["tau"]))
    row = sharp_rows(a, fine=True)
    verify_radial(row, b, direction, tau, c-Q(".000106"), c)
    inner.configure_width_grid(420, Q(7, 200), diagonal_degrees=DIAGONAL_DEGREE)
    inner.load_case(a, b, witness, probe=(direction, PROBE), radial_row=row,
                    signed_remainder=True)
    for lower, upper in record["window_rates"]:
        lo, hi = Q(lower), Q(upper)
        assert a <= lo < hi <= b
        gain = inner.run_test(enclose(lo), enclose(hi), enclose(NEAR), 620)
        assert gain < -enclose(Q(".006")), (lo, hi, gain)
    return [tuple(map(Q, endpoints)) for endpoints in record["window_rates"]]


def verify_point(job, rate=RIGHT):
    direction, record = job
    ctx.prec = 384
    row = sharp_rows(rate, fine=True)
    witness = record["witness"]
    tau = Q(witness["tau"])
    if record["case"] == "scalar":
        c = Q(witness["c"])
        verify_radial(row, rate, direction, tau, c-Q(".000106"), c)
        grid = 420
    else:
        assert record["case"] == "annular"
        schedule = [(Q(ul, 100)**2, Q(c)) for ul, c in witness["schedule"]]
        vector = probe_vector(direction, 48, rate, PROBE)
        verify_annular_gram(rate, 48, vector, tau, schedule, Q(".00012"), True)
        grid = record.get("width", 600)
    inner.configure_width_grid(grid, Q(7, 200), diagonal_degrees=DIAGONAL_DEGREE)
    inner.load_case(rate, rate, witness, probe=(direction, PROBE), radial_row=row,
                    signed_remainder=True)
    lo, hi = map(Q, record["bounds"])
    rate_ball = enclose(rate)
    upper = inner.run_test(rate_ball, rate_ball, enclose(hi), record["density"], enclose(lo))
    reserve = Q(record["reserve"])
    assert upper < -enclose(reserve), (lo, hi, upper)
    return lo, hi, reserve


def require_cover(left, right, intervals):
    edge = left
    for lo, hi in sorted(intervals):
        if lo > edge:
            break
        edge = max(edge, hi)
    assert edge >= right, (left, right, edge)


def verify_relative(left_reserve, right_reserve):
    paid = (enclose(left_reserve).sqrt()+enclose(right_reserve).sqrt())**2
    charge = enclose(RELATIVE_CURVATURE*(RIGHT-LEFT)**2/2)
    assert paid > charge
    print("relative chord surplus", (paid-charge).lower(), flush=True)


def verify_constants(direction):
    row=sharp_rows(LEFT,fine=True)
    total,finite,tau=map(Q,(".8801",".87995",".69"))
    verify_radial(row,RIGHT,direction,tau,finite,total)
    cutoff=Q(25,2)
    for left,right,coefficient,origin in row:
        if left>=cutoff:
            break
        panel_end=cutoff if right is None else min(right,cutoff)
        ratio=(arb(2).sqrt() if origin else enclose(2*panel_end).sqrt())/coefficient
        assert ratio < enclose(Q("5.468"))
    tail=(arb(2).sqrt()*enclose(cutoff).gamma_upper(enclose(Q(3,2)))*2/3)
    assert tail < enclose(Q(".000012902"))
    weighted=enclose(Q("5.468")*tau/(1-total)+Q(".000012902")/NEAR**2)
    pi=arb.pi()
    def phi(x):
        return (-arb(x)**2/2).exp()/(2*pi).sqrt()
    f1=phi(0)*(1+phi(1))
    y=((arb(5)-arb(17).sqrt())/2).sqrt(),((arb(5)+arb(17).sqrt())/2).sqrt()
    ycap=max((abs((2-v*v)*v)*phi(v)).upper() for v in y)
    f2=2*phi(1)+ycap*phi(0)+4*phi(1)*phi(arb(2).sqrt())
    angular=arb(3).sqrt()*(3*f1*enclose(RIGHT)+f2/enclose(LEFT)) \
                            / enclose(1-RIGHT**2)**enclose(Q(5,2))
    curvature=pi*angular*weighted
    print("relative curvature",curvature,flush=True)
    assert curvature < enclose(RELATIVE_CURVATURE)
    return curvature


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    ctx.prec = 384
    point, = [
        item for item in json.loads(WITNESSES.read_text())["point_rank_one"]
        if Q(item["rate"]) == PROBE
    ]
    direction = tuple(point["direction"])
    data = json.loads(INPUT.read_text())
    balls = [(direction, item) for item in data["bands"]]
    annuli = [(direction, item) for item in data["point"]]
    if args.workers == 1:
        bands = list(map(verify_ball, balls))
        point_bounds = list(map(verify_point, annuli))
    else:
        with ProcessPoolExecutor(args.workers) as pool:
            bands = list(pool.map(verify_ball, balls))
            point_bounds = list(pool.map(verify_point, annuli))

    require_cover(LEFT, RIGHT, [band for group in bands for band in group])
    require_cover(NEAR, Q(".016"), [(a,b) for a,b,w in point_bounds if w >= Q(".005")])
    require_cover(Q(".016"), LEFT_INNER, [(a,b) for a,b,w in point_bounds if w >= Q(".025")])
    require_cover(LEFT_INNER, FAR, [(a,b) for a,b,w in point_bounds if w > 0])

    verify_constants(direction)
    verify_relative(Q(".015"), Q(".005"))
    verify_relative(Q(".0013"), Q(".025"))
    verify_quadratic_cap()
    verify_curvature(LEFT, RIGHT, Q("1.04"))
    print("outer-inner seam surplus",
          verify_scaled_chord(LEFT, RIGHT, RIGHT_MARGIN, Q(0), Q("1.04")))
    print("strict inner comparison through", RIGHT, "at moment norm <=", FAR)


if __name__ == "__main__":
    main()
