'''Replay the strict inner D875 comparison and rate join through 221/250.'''

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import partial
import json
from pathlib import Path

from flint import ctx

import check_three_cell_radial_angular_price_inner as inner
from check_three_cell_d875_inner_08825 import NEAR, PROBE, require_cover, verify_point
from check_three_cell_d875_inner_08835 import INPUT as LEFT_INPUT, RIGHT as LEFT
from check_three_cell_d875_exterior_0884 import RATE as RIGHT, RADIUS
from check_three_cell_radial_angular_d875_fourth import verify_radial
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import (
    verify_curvature, verify_quadratic_cap, verify_scaled_chord,
)
from check_three_cell_sharp_angular_diagonal import sharp_rows, WITNESSES


INPUT = Path(__file__).with_name('three_cell_d875_inner_0884.json')
LEFT_RESERVE = Q('1.45e-6')


def verify_small_ball(direction, record):
    ctx.prec = 384
    a, b = map(Q, (record['row_rate'], record['upper_rate']))
    assert (a, b) == (LEFT, RIGHT)
    witness = record['witness']
    c, tau = map(Q, (witness['c'], witness['tau']))
    row = sharp_rows(a, fine=True)
    verify_radial(row, b, direction, tau, c-Q('.000106'), c)
    inner.load_case(a, b, witness, probe=(direction, PROBE), radial_row=row,
                    signed_remainder=True)
    intervals = []
    for lo, hi in (tuple(map(Q, pair)) for pair in record['window_rates']):
        assert a <= lo < hi <= b
        grid, density = (504, 1100) if hi <= Q('.88375') else (420, 620)
        inner.configure_width_grid(grid, Q(7, 200), diagonal_degrees=56)
        gain = inner.run_test(enclose(lo), enclose(hi), enclose(NEAR), density)
        reserve = Q('.01') if hi <= Q('.88375') else Q('.001')
        assert gain < -enclose(reserve), (lo, hi, gain)
        intervals.append((lo, hi))
    require_cover(LEFT, RIGHT, intervals)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    point, = [item for item in json.loads(WITNESSES.read_text())['point_rank_one']
              if Q(item['rate']) == PROBE]
    direction = tuple(point['direction'])
    data = json.loads(INPUT.read_text())
    verify_small_ball(direction, data['band'])
    jobs = [(direction, record) for record in data['point']]
    evaluate = partial(verify_point, rate=RIGHT)
    if args.workers == 1:
        bounds = list(map(evaluate, jobs))
    else:
        with ProcessPoolExecutor(args.workers) as pool:
            bounds = list(pool.map(evaluate, jobs))
    require_cover(NEAR, RADIUS, [(lo, hi) for lo, hi, reserve in bounds if reserve > 0])

    sufficient = []
    for record in json.loads(LEFT_INPUT.read_text())['point']:
        lo, hi = map(Q, record['bounds'])
        if Q(record['reserve'])*max(lo, NEAR)**2 > LEFT_RESERVE:
            sufficient.append((lo, hi))
    require_cover(NEAR, RADIUS, sufficient)
    ctx.prec = 100
    cap = Q('1.05')
    verify_quadratic_cap()
    verify_curvature(LEFT, RIGHT, cap)
    print('strict inner join surplus',
          verify_scaled_chord(LEFT, RIGHT, LEFT_RESERVE, Q(0), cap), flush=True)
    print('strict inner comparison through', RIGHT, 'at moment norm <=', RADIUS)


if __name__ == '__main__':
    main()
