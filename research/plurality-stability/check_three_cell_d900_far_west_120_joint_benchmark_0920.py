"""Replay a fixed-price joint-geometry diagnostic below the .125 D900 strip."""
import argparse
import json
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

from flint import arb, arb_mat, ctx

from check_three_cell_d900_adaptive_price_cover_0920 import (
    RECEIPT as BASE,
    SCHUR_PENALTY,
    SOURCE,
    add_angular_norms,
    matrix,
    radial_data,
    read,
)
from check_three_cell_d900_east_link_0920 import (
    PERMUTATIONS,
    VALUE_ERROR,
    inherited_prices,
    left_bank,
)
from check_three_cell_d900_high_x_root_slices_0920 import area, first_intersection
from check_three_cell_d900_joint_moment_0920 import directions
from check_three_cell_d900_joint_polytope_benchmark import (
    dot,
    evaluate,
    make_enclosures,
    support_rows,
)
from check_three_cell_d900_lower_join_0920 import ordered_corners, oriented_packet, rectangle
from check_three_cell_d900_residual_frontier_0920 import roots
from check_three_cell_d900_single_price_obstruction_0920 import aligned_head_gain
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_radial_residual_price import laguerre_values
from check_three_cell_scaled_hermite_chord import QUADRATIC_CAP, simplex_terms

DATA = Path(__file__).with_name("three_cell_d900_far_west_120_joint_benchmark_0920.json")
BANKS = ("far_west", "far_west_next", "far_west_130", "residual_root250_floor", "far_west_125")


def open_bank(tag):
    return BASE.with_name(f"three_cell_d900_{tag}_0920.json.xz")


def prices_for_tiles(tiles, recheck_left, jobs):
    bank = inherited_prices(tuple(open_bank(tag) for tag in BANKS))
    left_receipt = read(open_bank("far_west_125"))
    anchors = {str(tile["historical_cell"]): tile["anchors"]["first"] for tile in tiles}
    assert set(anchors.values()) <= set(left_receipt["anchors"].values())
    left = left_bank(dict(anchors=anchors, left_costs=left_receipt["left_costs"]),
                     not recheck_left, jobs)
    source = read(SOURCE)
    names = sorted({(name, orientation) for tile in tiles
                    for name, orientation, _ in tile["weights"]})
    index = {name: j for j, name in enumerate(names)}
    packets = [oriented_packet({**source, **bank[name]}, PERMUTATIONS[k]) for name, k in names]
    recipes = []
    pairs = set()
    for tile in tiles:
        row = tile["weights"]
        denominator = sum(w for _, _, w in row)
        assert denominator in (16, 256)
        weights = tuple(sorted((index[name, k], Q(w, denominator)) for name, k, w in row))
        assert all(w > 0 for _, w in weights)
        assert len({j for j, _ in weights}) == len(weights)
        recipes.append(weights)
        pairs.update(combinations((j for j, _ in weights), 2))
    bounds, norms, ends = radial_data(packets, source, tuple(sorted(pairs)))
    add_angular_norms(packets, norms, ends)
    models = []
    for row in recipes:
        c = sum(enclose(w) * bounds[j][0] for j, w in row)
        c -= sum(enclose(w * v) * norms[j, k] for (j, w), (k, v) in combinations(row, 2))
        ell = sum((enclose(w) * bounds[j][1] for j, w in row), matrix(((0, 0, 0), (0, 0, 0))))
        models.append((c, ell, matrix(SCHUR_PENALTY), left))
    return models


def transformed(rate):
    x = enclose(rate)
    v, d, _ = simplex_terms(x)
    cap = enclose(QUADRATIC_CAP)
    return v / x - cap * x, (x * d - v - cap * x*x) / (2 * x**3)


def verify_witness(raw, tile, model):
    edges = tuple(map(Q, raw["edges"]))
    widths = tuple(tuple(map(Q, row)) for row in raw["widths"])
    assert len(edges) == len(widths) + 1 and edges[0] == 1 and edges[-1] == 0
    masses = tuple(a - b for a, b in zip(edges[:-1], edges[1:], strict=True))
    assert min(masses) > 0 and all(len(row) == 3 and sum(row) == 1 and min(row) >= 0 for row in widths)
    assert all(sum(m * row[i] for m, row in zip(masses, widths, strict=True)) == Q(1, 3)
               for i in range(3))
    assert max(map(max, widths)) < Q(".735")

    probes = directions()
    degree = len(probes[0])
    primitive = []
    for edge in edges[:-1]:
        s = enclose(edge)
        ls = laguerre_values(-s.log(), degree)
        primitive.append(tuple(s * (ls[n - 1] - ls[n]) for n in range(1, degree + 1)))
    primitive.append((arb(0),) * degree)
    moments = []
    for p in probes:
        differences = [
            sum(enclose(q) * (b - a) for q, a, b in zip(p, lo, hi, strict=True))
            for lo, hi in zip(primitive[:-1], primitive[1:], strict=True)
        ]
        moments.append(tuple(sum(enclose(row[i]) * a for row, a in zip(widths, differences, strict=True))
                             for i in range(3)))
    beta = arb_mat([list(a) for a in moments])
    z = (beta[0, 0], -beta[0, 2], beta[1, 0], -beta[1, 2])
    for a, (lo, hi) in zip(z, (*tile["first"], *tile["second"]), strict=True):
        assert enclose(Q(lo)) < a < enclose(Q(hi))
    x, y = z[:2]
    assert x < 2*y and y < 2*x

    c, ell, theta, lbank = model
    action = theta * beta
    right = c + sum(beta[a, b] * (action[a, b] + ell[a, b]) for a in range(2) for b in range(3))
    assert right > enclose(Q(".0016433"))
    c0, t0, eta0 = lbank[tile["anchors"]["first"]]
    left = enclose(c0 + VALUE_ERROR) + sum(enclose(t0) * v*v + enclose(q) * v
                                           for v, q in zip(moments[0], eta0, strict=True))
    assert left < 0

    a, b = Q(".892"), Q(".920")
    fa, fb = transformed(a)[0], transformed(b)[0]
    endpoint = Q(7311, 8000)
    mix = (endpoint**2 - a**2) / (b*b - a*a)
    half_step = (b - a) / 128
    debits = []
    for mid in (endpoint - half_step, endpoint + half_step):
        fm, fp = transformed(mid)
        gap = enclose(1 - mix)*fa + enclose(mix)*fb - fm - fp*enclose(endpoint**2 - mid**2)
        debits.append(enclose(b/mix) * (gap + enclose((1 - mix)/a)*left))
    charged = right + enclose(VALUE_ERROR) + max(debits, key=lambda x: x.lower())
    assert charged > enclose(Q(".0017452"))
    order = 96
    rate = Q(".920")
    tail = enclose((1 + rate) * rate**(order + 1))
    aligned_upper = aligned_head_gain(edges, widths, order) + tail
    assert aligned_upper < enclose(Q("-.22062"))
    print("Directed aligned gain upper", aligned_upper.upper().str(12))
    print("Ordinary width witness, physical joint head", [u.str(12) for u in z])
    print("Fixed price raw right expression", right.str(12), "charged expression", charged.str(12))
    print("All width caps below .735, so the AS9 alternating shell gate cannot violate")


def minimum_rf1_slack(tile, vertices, outer_roots):
    first = ordered_corners(rectangle(tile["first"]))
    second = {v[2:] for v in vertices}
    pieces = tuple((first_intersection(first, root), root["rows"][-16:]) for root in outer_roots)
    assert sum(area(poly) for poly, _ in pieces) == area(first) > 0
    return min(b - max(dot(n[:2], v) for v in poly) - max(dot(n[2:], v) for v in second)
               for poly, rows in pieces if poly for n, b in rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay-left", action="store_true")
    parser.add_argument("--jobs", type=int, default=3)
    args = parser.parse_args()
    ctx.prec = 500
    data = json.loads(DATA.read_text())
    tiles = data["tiles"]
    assert len(tiles) == 18 and len({t["historical_cell"] for t in tiles}) == 18
    models = prices_for_tiles(tiles, args.replay_left, args.jobs)
    saved_support = {}
    joint_excess, rf1_slack = -Q(1), Q(1)
    outer_roots = tuple(roots())[247:249]
    worst = (arb(-1), None)
    for tile, model in zip(tiles, models, strict=True):
        key = tuple((tuple(v), tuple(eta), tuple(xi), z) for v, eta, xi, z in tile["cuts"])
        if key not in saved_support:
            saved_support[key] = tuple(support_rows(tile))
        vertices, _, joint_rows, _ = make_enclosures(tile, saved_support[key])
        excess = max(dot(n, vertex) - b for n, b in joint_rows for vertex in vertices)
        joint_excess = max(joint_excess, excess)
        rf1_slack = min(rf1_slack, minimum_rf1_slack(tile, vertices, outer_roots))
        assert excess < 0
        # The halfspaces omitted by the product construction are redundant here.
        # The joint and product vertex maxima for each fixed price coincide.
        _, charged, _ = evaluate(vertices, tile, model)
        serial = tile["historical_cell"]
        print("tile", serial, "joint and product charged upper", charged.str(14), flush=True)
        if charged > worst[0]:
            worst = (charged, serial)
        if serial == data["witness_tile"]:
            verify_witness(data["width_witness"], tile, model)
    assert joint_excess < -Q(".14558") and rf1_slack > Q(".73798")
    assert worst[1] == 2880 and worst[0] < enclose(Q(".001747493"))
    print("All 18 tile polytopes unchanged")
    print("Least discarded-row slack exceeds .14558 and RF1 slack exceeds .73798")
    print("Largest directed charged upper", worst[0].str(15), "on tile", worst[1])


if __name__ == "__main__":
    main()
