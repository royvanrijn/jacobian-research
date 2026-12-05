"""Verify the strict D875 endpoint reserve on the detached annulus."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
import lzma
from pathlib import Path

from check_three_cell_d875_exterior_0884 import REF, evaluate
import check_three_cell_radial_angular_d875_seventh_outer as exterior
from check_three_cell_radial_angular_price_band import energy, subdivide
from check_three_cell_radial_angular_price_secants import SCALE
from check_three_cell_sharp_angular_diagonal import WITNESSES


INPUT = Path(__file__).with_name("three_cell_d875_reserve_0884.json.xz")
LOWER = Q(".035")
UPPER = Q(".08")
RESERVE = Q(".0000084")


def quadratic_range(triangle):
    """Range of squared norm on an ordered moment triangle."""
    values = list(map(energy, triangle))
    lower, upper = min(values), max(values)
    for a, b in zip(triangle, triangle[1:] + triangle[:1], strict=True):
        quadratic = energy(tuple(y-x for x, y in zip(a, b, strict=True)))
        if quadratic:
            linear = energy(b) - energy(a) - quadratic
            t = -linear / (2 * quadratic)
            if 0 < t < 1:
                lower = min(lower, energy(a) + t * (linear + t * quadratic))
    # The origin is the only interior critical point. It is an extreme point
    # of the encompassing ordered polygon, so it cannot be inside a child.
    return lower, upper


def verify_detached_reserve(workers=1):
    with lzma.open(INPUT, "rt") as source:
        data = json.load(source)
    point, = [entry for entry in json.loads(WITNESSES.read_text())["point_rank_one"]
              if Q(entry["rate"]) == REF]
    direction = tuple(point["direction"])
    caps = tuple(map(Q, point["caps"]))
    old = exterior.read(exterior.RECEIPT)
    edges = tuple(map(Q, old["edges"]))
    assert edges[0] == 1 and edges[-1] == 0
    assert all(a > b for a, b in zip(edges, edges[1:]))
    assert tuple(old["direction"]) == direction and len(direction) == 48
    assert tuple(map(Q, old["caps"])) == caps
    jobs = [(record, edges, direction) for record in data["prices"]]
    if workers == 1:
        constants = list(map(evaluate, jobs))
    else:
        with ProcessPoolExecutor(workers) as pool:
            constants = list(pool.map(evaluate, jobs))
    prices = [
        (C, Q(record["tau"]), tuple(sorted(Q(x, SCALE) for x in record["price"]["eta"])))
        for record, C in zip(data["prices"], constants, strict=True)
    ]
    accepted = dict(data["priced"])
    outside = set(data["outside"])
    assert len(accepted) == len(data["priced"]) == 102
    assert len(outside) == len(data["outside"]) == 338
    assert not accepted.keys() & outside
    assert set(accepted.values()) == set(range(len(prices)))
    leaves = accepted.keys() | outside
    prefixes = {path[:i] for path in leaves for i in range(1, len(path))}
    assert not leaves & prefixes
    seen = set()
    worst = Q(-1)

    def visit(path, triangle):
        nonlocal worst
        if path in prefixes:
            for i, subtriangle in enumerate(subdivide(triangle)):
                visit(path + str(i), subtriangle)
            return
        assert path in leaves and path not in seen
        seen.add(path)
        if path in outside:
            low, high = quadratic_range(triangle)
            assert high < LOWER**2 or low > UPPER**2
            return
        C, tau, prices_eta = prices[accepted[path]]
        bound = C + max(
            tau * energy(v) + sum(a*b for a, b in zip(prices_eta, exterior.label(v), strict=True))
            for v in triangle
        )
        assert bound < -RESERVE
        worst = max(worst, bound)

    u, v = caps
    assert 0 < u/2 < v and 0 < v/2 < u
    zero = (Q(0), Q(0))
    visit("0", (zero, (u, u/2), (u, v)))
    visit("1", (zero, (u, v), (v/2, v)))
    assert seen == leaves
    print("D875 endpoint annulus, priced leaves", len(accepted),
          "selected prices", len(prices), "strict reserve", float(-worst), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    verify_detached_reserve(parser.parse_args().workers)
