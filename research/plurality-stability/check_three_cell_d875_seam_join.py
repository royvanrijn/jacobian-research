"""Directed angular prices and continuous D875 seam comparison through .881."""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import argparse
import json
from pathlib import Path

from flint import ctx

import check_three_cell_radial_angular_price_inner as inner
from check_three_cell_d875_exterior_08806 import END
from check_three_cell_radial_angular_d875_fourth import verify_radial
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import verify_curvature, verify_scaled_chord
from check_three_cell_sharp_angular_diagonal import sharp_rows, WITNESSES


RATE = Q(".881")
PROBE = Q(".875")
TOTAL = Q(".8764590")
HEAD = Q(".8763985")
TAU = Q(".657")
RELATIVE_MARGIN = Q(".0048")


def verify_window(job):
    direction, record, density = job
    ctx.prec = 384
    witness = record["witness"]
    assert Q(witness["c"]) == TOTAL and Q(witness["tau"]) == TAU
    row = sharp_rows(RATE, fine=True)
    inner.configure_width_grid(600, Q(7, 200), diagonal_degrees=56)
    inner.load_case(RATE, RATE, witness, probe=(direction, PROBE), radial_row=row,
                    signed_remainder=True)
    lo, hi = Q(record["lo"]), Q(record["hi"])
    rate = enclose(RATE)
    gain = inner.run_test(rate, rate, enclose(hi), density, enclose(lo))
    assert gain < -enclose(RELATIVE_MARGIN), (lo, hi, gain)
    print("relative upper", gain, "at", RATE, "on", lo, hi, flush=True)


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
    verify_radial(sharp_rows(RATE, fine=True), RATE, direction, TAU, HEAD, TOTAL)
    records = json.loads(Path(__file__).with_name("three_cell_d875_seam_0881.json").read_text())
    first, second = records
    assert Q(first["lo"]) == Q(".0198") and Q(first["hi"]) == Q(second["lo"]) == Q(".0206")
    assert Q(second["hi"]) == Q(".0212")
    jobs = list(zip([direction] * 2, records, (1550, 2100), strict=True))
    if args.workers == 1:
        for job in jobs:
            verify_window(job)
    else:
        with ProcessPoolExecutor(args.workers) as pool:
            list(pool.map(verify_window, jobs))

    left_margin = Q(".00000001")
    right_margin = RELATIVE_MARGIN * Q(".020")**2
    verify_curvature(END, RATE)
    surplus = verify_scaled_chord(END, RATE, left_margin, right_margin)
    print("D875 seam join through", RATE, "with surplus", surplus)


if __name__ == "__main__":
    main()
