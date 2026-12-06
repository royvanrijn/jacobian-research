"""Replay joint .892 endpoint prices on six exact moment regions."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

from check_three_cell_d900_adaptive_price_cover_0920 import SOURCE, read
from check_three_cell_d900_corner_head_support import clip
from check_three_cell_d900_joint_moment_0920 import affine, complete, directions
from check_three_cell_d900_north_positive_0920 import per_corner_debits
from check_three_cell_radial_angular_price_secants import certify_price
from check_three_cell_sharp_angular_diagonal import sharp_rows

DATA = Path(__file__).with_name("three_cell_d900_residual_root249_joint_left_0892.json.xz")
RATE = Q(".892")
THETA = ((Q(485265, 524288), Q(-888617, 16777216)),
         (Q(-888617, 16777216), Q(1574433, 8388608)))
TAIL = Q(52387, 10**10)
ROW = ((Q(0), Q(4, 5)),)
RESOLUTION = (264, 360, 156, 144, 18)
VALUE_ERROR = Q(1, 10**6)
NEAR_ROOT = (".124", ".138")
NEXT_ROW = ("293/3750", ".0862")
MID_ROOT = ("193/1500", "2/15")
SCOPES = {
    # Bounds are first x, first y, second x, second y, and the .892 gain cap.
    "single": (MID_ROOT, (".062", "1051/15000"), (".03", ".04"), ("0", ".01"), "-.0014473"),
    "group": (MID_ROOT, (".062", "293/3750"), (".02", ".05"), ("0", ".03"), "-.0007526"),
    "triangle": (NEAR_ROOT, (".062", "293/3750"), (".02", ".05"), ("0", ".04"), "-.0005625"),
    "next-0": (NEAR_ROOT, NEXT_ROW, (".04", ".06"), (".02", ".04"), "-.0005196"),
    "next-1": (NEAR_ROOT, NEXT_ROW, (".06", ".07"), (".025", ".05"), "-.0003136"),
    "next-2": (NEAR_ROOT, NEXT_ROW, (".07", ".08"), (".03", ".06"), "-.0002618"),
}


def label(x, y):
    return x, y-x, -y


def vertices(scope):
    x, y, u, v, _ = scope
    a, b = map(Q, x)
    c, d = map(Q, y)
    first = clip(((a, c), (b, c), (b, d), (a, d)), (Q(1, 2), Q(-1)), Q(0))
    second = tuple(product(map(Q, u), map(Q, v)))
    return tuple((label(*p), label(*q)) for p, q in product(first, second))


def verify(args):
    name, packet, replay = args
    scope = SCOPES[name]
    edges = tuple(map(Q, read(SOURCE)["survival_edges"]))
    masses = tuple(a-b for a, b in zip(edges, edges[1:]))
    g = tuple(tuple(map(Q, row)) for row in packet["radial_template"])
    p = packet["price"]
    assert edges[0] == 1 and edges[-1] == 0 and min(masses) > 0
    assert len(g) == len(masses) and g[-1] == (0, 0, 0)
    assert all(len(row) == 3 and sum(row) == 0 for row in g)
    assert all(sum(a*b for a, b in zip(masses, col, strict=True)) == 0
               for col in zip(*g, strict=True))
    assert len(p["eta"]) == 2 and all(len(row) == 3 for row in p["eta"])
    intercept = Q(packet["intercept"])
    if replay:
        coeff = directions()
        residual = complete(RATE, coeff, sharp_rows(RATE, True), p, THETA, ROW, edges, g, TAIL)
        _, upper = certify_price((RATE, RATE, edges, 0, p, ROW, Q(1), True, True,
                                  (Q(1), coeff), RESOLUTION), radial_residual=residual)
        assert upper <= intercept, (name, upper, intercept)
    bound = intercept+affine(vertices(scope), p, THETA)+VALUE_ERROR
    assert bound < Q(scope[-1]), (name, bound, scope[-1])
    debit, = per_corner_debits((bound,))
    return name, bound, debit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("--geometry-only", action="store_true")
    args = parser.parse_args()
    data = read(DATA)
    assert set(data) == set(SCOPES)
    inputs = ((name, data[name], not args.geometry_only) for name in SCOPES)
    with ProcessPoolExecutor(args.jobs) as pool:
        for name, bound, debit in pool.map(verify, inputs):
            print(name, "uniform .892 upper", float(bound), "uniform joining debit", debit, flush=True)


if __name__ == "__main__":
    main()
