"""Two-probe right-endpoint prices on a first-head box: a directed product cover of the conditional second head.

A box record fixes a rate r, a first-head box [x0,x1] x [y0,y1] intersected with y >= x/2 (polygon T0), and
  * support rows (v, eta, xi, h): directed caps q . (x2, y2) <= h for every balanced width profile whose
    first head lies in T0 (conditional head support, the bound of check_three_cell_d900_corner_head_support);
  * an initial grid of square windows covering the box given by the four axis caps;
  * a quadtree: each grid window is accepted with a fitted two-probe price packet, excluded by one support
    row, or split into its four quarters.
Every accepted packet is replayed: directed two-probe radial completion and signed secant pricing at r give a
fixed intercept, and the convex joint price is maximized at the vertices of T0 x window. The result is a
strict upper for the aligned-arc gain relative to the simplex at r, for every profile with first head in T0.

usage: check_three_cell_d900_band_joint.py BOX.json.xz [--workers W]
The receipt holds one box record or a list of them.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import product
import json
import lzma
from pathlib import Path

from flint import ctx

import check_three_cell_d900_corner_head_support as S
from check_three_cell_d900_joint_moment_0920 import affine, complete, directions
from check_three_cell_radial_angular_price_secants import certify_price
from check_three_cell_sharp_angular_diagonal import sharp_rows

VALUE_ERROR = Q(1, 10**6)
AXES = {"x+": (Q(1), Q(0)), "x-": (Q(-1), Q(0)), "y+": (Q(0), Q(1)), "y-": (Q(0), Q(-1))}


def label(x, y):
    return x, y - x, -y


def first_polygon(box):
    x0, x1, y0, y1 = map(Q, box)
    assert x0 < x1 and y0 < y1
    return S.clip(((x0, y0), (x1, y0), (x1, y1), (x0, y1)), (Q(1, 2), Q(-1)), Q(0))


def verify_support(job):
    """Directed cap of one linear second-head functional over T0."""
    row, T0 = job
    ctx.prec = 300
    v, eta, xi = (tuple(map(Q, row[k])) for k in ("v", "eta", "xi"))
    U, _ = S.bound(v, eta, xi, T0)
    cap = Q(row["directed"])
    assert U < S.enclose(cap), (row["name"], U, cap)
    return row["name"], v, cap


def replay(job):
    """Directed upper of one accepted two-probe packet over T0 x window."""
    packet, rate, T0, window = job
    assert Q(packet["rate"]) == rate and Q(packet["c"]) == Q(4, 5)
    edges = tuple(map(Q, packet["edges"]))
    assert edges[0] == 1 and edges[-1] == 0 and all(a > b for a, b in zip(edges, edges[1:]))
    masses = tuple(a - b for a, b in zip(edges, edges[1:]))
    g = tuple(tuple(map(Q, row)) for row in packet["template"])
    assert len(g) == len(masses) and g[-1] == (0, 0, 0) and all(sum(row) == 0 for row in g)
    assert all(sum(a * b for a, b in zip(masses, col, strict=True)) == 0 for col in zip(*g, strict=True))
    theta = tuple(tuple(map(Q, row)) for row in packet["theta"])
    assert len(theta) == 2 and theta[0][1] == theta[1][0]
    price = packet["price"]
    assert len(price["eta"]) == 2 and all(len(row) == 3 for row in price["eta"])
    schedule = ((Q(0), Q(packet["c"])),)
    coeff = directions()
    residual = complete(rate, coeff, sharp_rows(rate, True), price, theta, schedule, edges, g, Q(packet["tail"]))
    _, intercept = certify_price((rate, rate, edges, 0, price, schedule, Q(1), True, True,
                                  (Q(1), coeff), tuple(packet["resolution"])), radial_residual=residual)
    u0, u1, v0, v1 = window
    vertices = [(label(*p), label(*q)) for p, q in product(T0, product((u0, u1), (v0, v1)))]
    bound = intercept + affine(vertices, price, theta) + VALUE_ERROR
    assert bound < 0, (window, bound)
    return window, bound


def verify_box(record, workers):
    """Returns (rate, T0, least certified reserve) for one box record."""
    rate = Q(record["rate"])
    T0 = first_polygon(record["box"])
    with ProcessPoolExecutor(workers) as pool:
        rows = {name: (v, cap) for name, v, cap in pool.map(verify_support, [(r, T0) for r in record["support"]])}
        for name, q in AXES.items():
            assert rows[name][0] == q, name
        umin, umax = -rows["x-"][1], rows["x+"][1]
        vmin, vmax = -rows["y-"][1], rows["y+"][1]
        step = Q(record["step"])
        gu, gv = Q(record["grid_origin"][0]), Q(record["grid_origin"][1])
        nu, nv = record["grid_shape"]
        assert gu <= umin and gv <= vmin and gu + nu * step >= umax and gv + nv * step >= vmax
        accepted = {tuple(map(Q, a["window"])): a["packet"] for a in record["accepted"]}
        excluded = {tuple(map(Q, e["window"])): e["halfplane"] for e in record["excluded"]}
        assert not accepted.keys() & excluded.keys()
        used, todo = set(), []

        def cover(w):
            if w in accepted:
                used.add(w)
                todo.append(w)
                return
            if w in excluded:
                used.add(w)
                q, h = rows[excluded[w]]
                assert min(q[0] * u + q[1] * v for u in w[:2] for v in w[2:]) > h, (w, excluded[w])
                return
            u0, u1, v0, v1 = w
            um, vm = (u0 + u1) / 2, (v0 + v1) / 2
            for a, b in ((u0, um), (um, u1)):
                for c, d in ((v0, vm), (vm, v1)):
                    cover((a, b, c, d))

        for i in range(nu):
            for j in range(nv):
                cover((gu + i * step, gu + (i + 1) * step, gv + j * step, gv + (j + 1) * step))
        assert used == accepted.keys() | excluded.keys(), "unused windows"
        packets = record["packets"]
        jobs = [(packets[accepted[w]], rate, T0, w) for w in todo]
        least = None
        for w, bound in pool.map(replay, jobs):
            least = -bound if least is None else min(least, -bound)
    print("two-probe box", [str(x) for x in record["box"]], "rate", rate, "windows", len(todo),
          "excluded", len(excluded), "support rows", len(rows), "least reserve", float(least), flush=True)
    return rate, T0, least


def load(path):
    with lzma.open(path, "rt") as f:
        return json.load(f)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("box", type=Path)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    records = load(args.box)
    for record in records if isinstance(records, list) else [records]:
        verify_box(record, args.workers)


if __name__ == "__main__":
    main()
