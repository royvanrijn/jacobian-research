"""Replay the inner D875 comparison and continuous rate join through 883/1000."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import partial
import json
from pathlib import Path

from flint import ctx

from check_three_cell_d875_exterior_08825 import RATE as LEFT, RESERVE as OLD_EXTERIOR_RESERVE
from check_three_cell_d875_inner_08825 import (
    FAR as OLD_INNER_RADIUS, INPUT as OLD_INPUT, NEAR, PROBE,
    require_cover, verify_ball, verify_point,
)
from check_three_cell_scaled_hermite_chord import (
    verify_curvature, verify_quadratic_cap, verify_scaled_chord,
)
from check_three_cell_sharp_angular_diagonal import WITNESSES


RIGHT = Q(883, 1000)
RADIUS = Q(47, 2000)
LEFT_RESERVE = Q("8e-7")
INPUT = Path(__file__).with_name("three_cell_d875_inner_0883.json")


def verify_inner_join(left, right, radius, left_reserve, input_file, old_input,
                      old_radius, old_exterior_reserve, workers):
    point, = [entry for entry in json.loads(WITNESSES.read_text())["point_rank_one"]
              if Q(entry["rate"]) == PROBE]
    direction = tuple(point["direction"])
    data = json.loads(input_file.read_text())

    intervals = verify_ball((direction, data["band"]))
    require_cover(left, right, intervals)
    jobs = [(direction, record) for record in data["point"]]
    evaluate = partial(verify_point, rate=right)
    if workers == 1:
        bounds = list(map(evaluate, jobs))
    else:
        with ProcessPoolExecutor(workers) as pool:
            bounds = list(pool.map(evaluate, jobs))
    require_cover(NEAR, radius, [(lo, hi) for lo, hi, reserve in bounds if reserve > 0])

    # Inherited exact pointwise reserves at the previous endpoint.
    old = json.loads(old_input.read_text())
    sufficient = []
    for record in old["point"]:
        lo, hi = map(Q, record["bounds"])
        if Q(record["reserve"]) * max(lo, NEAR)**2 > left_reserve:
            sufficient.append((lo, hi))
    require_cover(NEAR, old_radius, sufficient)
    assert old_exterior_reserve > left_reserve
    ctx.prec = 100
    cap = Q("1.04")
    verify_quadratic_cap()
    verify_curvature(left, right, cap)
    print("annular join surplus", verify_scaled_chord(left, right, left_reserve, Q(0), cap))
    print("strict inner comparison through", right, "at moment norm <=", radius)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    verify_inner_join(LEFT, RIGHT, RADIUS, LEFT_RESERVE, INPUT, OLD_INPUT,
                      OLD_INNER_RADIUS, OLD_EXTERIOR_RESERVE, args.workers)


if __name__ == "__main__":
    main()
