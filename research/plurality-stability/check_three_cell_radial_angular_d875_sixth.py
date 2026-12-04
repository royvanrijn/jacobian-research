"""Directed comparison on the sixth D875 slab, [.875,.8775]."""

import argparse
from fractions import Fraction as Q
import json
import lzma
from pathlib import Path

from flint import arb, ctx

import check_three_cell_radial_angular_price_inner as inner
from check_three_cell_radial_angular_d875_fourth import angular_curvature, tilted_row, verify_radial
from check_three_cell_radial_angular_probe_transition import verify_chord, verify_endpoint
from check_three_cell_sharp_angular_diagonal import sharp_rows, WITNESSES
from check_three_cell_radial_angular_prices import enclose


REFERENCE = LOW = Q(".875")
HIGH = Q(".8775")
SMALL = Q(".008")
OLD_OUTER = Q(".016")
OUTER = Q(".020")
OUTER_RESERVE = Q(".000010")
RELATIVE_CUTOFF = Q(".018")
RESERVE_TO_CUTOFF = Q(".020")
RESERVE_TO_OUTER = Q(".0124")
CURVATURE = Q(5094)

RECEIPT = Path(__file__).with_name("three_cell_radial_angular_d875_sixth.json.xz")


def check_curvature(direction):
    tau = Q(".6168")
    verify_radial(list(tilted_row(LOW)), HIGH, direction, tau, Q(".9999516"), Q(1))
    tail = arb(2)/3 * enclose(Q(18)).gamma_upper(arb(3)/2)
    weight = enclose(tau/Q(".06")) + tail/enclose(SMALL**2)
    angular = max(angular_curvature(Q(j, 10000), Q(j+1, 10000)) for j in range(8750, 8775))
    assert angular*weight < enclose(CURVATURE)
    return enclose(CURVATURE*(HIGH-LOW)**2/2)


def verify_inner(records, direction):
    ctx.prec = 384
    charge = check_curvature(direction)
    inner.configure_width_grid(420, Q(7, 200), diagonal_degrees=56)
    band_row = sharp_rows(LOW, fine=True)
    point_row = sharp_rows(HIGH, fine=True)
    verify_radial(band_row, HIGH, direction, Q(".64"), Q(".86493"), Q(".865"))
    verify_radial(point_row, HIGH, direction, Q(".66"), Q(".85783"), Q(".8579"))

    def load(record, is_point):
        lo, c, tau, row = ((HIGH, ".8579", ".66", point_row) if is_point
                           else (LOW, ".865", ".64", band_row))
        inner.load_case(lo, HIGH, dict(records[record], c=c, tau=tau), probe=(direction, REFERENCE),
                        radial_row=row, signed_remainder=True)

    load("L", False)
    for j in range(1750, 1755):
        a,b = map(enclose, (Q(j,2000), Q(j+1,2000)))
        assert inner.run_test(a, b, enclose(SMALL), 530) < 0

    tests = (
        ("M", ".008",  ".0115", "1",   530),
        ("N", ".0112", ".0126", "1",   530),
        ("N", ".0125", ".0145", "1",   530),
        ("N", ".014",  ".016",  ".97", 620),
        ("Z", ".0155", ".018",  ".95", 620),
        ("Z", ".0175", ".020",  ".93", 620),
    )
    previous = SMALL
    for name, lo, hi, scale, density in tests:
        a,b,k = map(Q, (lo, hi, scale))
        assert a <= previous < b
        load(name, True)
        rate, kk = enclose(HIGH), enclose(k)
        value = inner.run_test(rate, rate, enclose(k*b), density, enclose(k*a))
        upper = inner.TAU-kk*inner.GAMMA+kk*kk*(value+inner.GAMMA-inner.TAU)
        # Fifth-slab reserves apply up to .016. For amplitudes beyond .016
        # its absolute outer reserve yields the stated relative lower bound.
        old = Q(".009")
        if previous >= OLD_OUTER:
            old = Q(".0000141")/OUTER**2
        reserve = RESERVE_TO_CUTOFF if b <= RELATIVE_CUTOFF else RESERVE_TO_OUTER
        assert upper < -enclose(reserve), (a,b,upper)
        assert (enclose(old).sqrt()+enclose(reserve).sqrt())**2 > charge
        print("inner", HIGH, previous, b, upper.upper(), flush=True)
        previous=b
    assert previous == OUTER


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    with lzma.open(RECEIPT, "rt") as source:
        data = json.load(source)
    point, = [rec for rec in json.loads(WITNESSES.read_text())["point_rank_one"]
              if Q(rec["rate"]) == REFERENCE]
    direction = tuple(point["direction"])
    caps = tuple(map(Q, point["caps"]))
    assert len(direction) == 48
    assert tuple(data["direction"]) == direction and tuple(map(Q,data["caps"])) == caps
    edges = tuple(map(Q, data["edges"]))
    ctx.prec = 384
    verify_endpoint(data, (HIGH, "875", OUTER, OUTER_RESERVE), edges, args.workers,
                    (REFERENCE, direction, caps))
    verify_chord(LOW, HIGH, Q("3.86"), Q(".0000141"), OUTER_RESERVE)
    verify_inner(data["phase"], direction)


if __name__ == "__main__":
    main()
