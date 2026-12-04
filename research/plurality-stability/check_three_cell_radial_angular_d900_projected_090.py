"""Directed comparison on a projected D900 moment box at 9/10."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import combinations
import json
import lzma
from pathlib import Path

from check_three_cell_radial_angular_d875_projected_088 import (
    adverse_vertices, joint_vertex_upper, label_corners, verify_price,
)
from check_three_cell_radial_angular_probe_transition import verify_chord
from check_three_cell_sharp_angular_diagonal import WITNESSES


RATE = Q(".900")
RECEIPT = Path(__file__).with_name("three_cell_radial_angular_d900_projected_090.json.xz")


def split_vertices(vertices, split):
    left,right,boundary = [],[],[]
    for vertex in vertices:
        coordinate = -vertex[1][2]
        if coordinate <= split:
            left.append(vertex)
        if coordinate >= split:
            right.append(vertex)
    for (a,b) in combinations(vertices,2):
        ya,yb = -a[1][2],-b[1][2]
        if min(ya,yb) < split < max(ya,yb):
            lam = (split-ya)/(yb-ya)
            boundary.append(tuple(tuple((1-lam)*x+lam*y for x,y in zip(u,v,strict=True))
                                  for u,v in zip(a,b,strict=True)))
    return left+boundary,right+boundary


def verify_box(data, constants, center, halfwidth, reserve):
    split = Q(data["split"])
    assert split == Q(".09")
    corners = label_corners([(u-halfwidth,u+halfwidth) for u in center])
    upper = []
    for indices in ((0,1,3),(0,2,3)):
        verts = adverse_vertices(data["strips"],constants[:4],[corners[i] for i in indices],reserve)
        for price,c,part in zip(data["main"],constants[4:],split_vertices(verts,split),strict=True):
            if part:
                upper.append(joint_vertex_upper(price,c,part))
    worst = max(upper)
    assert worst < -reserve, upper
    print("projected D900 cell", center, "halfwidth", halfwidth, "proved margin", float(reserve),
          "split", split, "conditional upper", float(worst), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    with lzma.open(RECEIPT, "rt") as source:
        data = json.load(source)
    assert Q(data["rate"]) == Q(data["probe_rate"]) == RATE
    inputs = json.loads(WITNESSES.read_text())
    first, = [rec["direction"] for rec in inputs["point_rank_one"] if Q(rec["rate"]) == RATE]
    second = inputs["point_rank_two"]["second_direction"]
    assert data["direction1"] == first and data["direction"] == second
    directions = tuple(map(tuple,(first,second)))
    assert all(len(d) == 48 for d in directions)
    edges = tuple(map(Q,data["edges"]))
    assert edges[0] == 1 and edges[-1] == 0 and all(a > b for a,b in zip(edges,edges[1:]))
    resolution = tuple(data["resolution"])
    assert len(data["strips"]) == 4 and len(data["main"]) == 2
    near_lo,near_hi = Q(".8899"),Q(".8901")
    cases = [(RATE,RATE),(near_lo,near_hi)]
    jobs = [(i,p,edges,directions,resolution,lo,RATE,hi)
            for lo,hi in cases for i,p in enumerate([*data["strips"],*data["main"]])]
    if args.workers == 1:
        constants = list(map(verify_price, jobs))
    else:
        with ProcessPoolExecutor(args.workers) as pool:
            constants = list(pool.map(verify_price, jobs))
    point, band = constants[:6],constants[6:]
    center = tuple(map(Q,data["center"]))
    halfwidth,reserve = Q(data["halfwidth"]),Q(data["reserve"])
    assert center == (Q("29598001/125000000"), Q("165768159/1000000000"))
    assert (halfwidth,reserve) == (Q(".00595"),Q(".000026"))
    verify_box(data,point,center,halfwidth,reserve)

    center,halfwidth = (Q(".239"),Q(".206")),Q(".0086")
    right_reserve = Q(".001")
    verify_box(data,band,center,halfwidth,reserve)
    verify_box(data,point,center,halfwidth,right_reserve)
    verify_chord(near_lo,RATE,Q("5.25"),Q(0),right_reserve-reserve)


if __name__ == "__main__":
    main()
