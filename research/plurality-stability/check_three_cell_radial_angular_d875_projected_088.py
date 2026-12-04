"""Directed two-probe elimination of a projected D875 moment box at .880."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import product
import json
import lzma
from pathlib import Path

from flint import ctx

from check_three_cell_radial_angular_price_secants import certify_price, SCALE
from check_three_cell_radial_angular_probe_transition import probe_vector, verify_annular_gram
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_sharp_angular_diagonal import WITNESSES


RATE = Q(".880")
REFERENCE = Q(".875")
RECEIPT = Path(__file__).with_name("three_cell_radial_angular_d875_projected_088.json.xz")


def label_corners(intervals):
    return [(x,y-x,-y) for x,y in product(*intervals)]


def squared(vector):
    return sum(a*a for a in vector)


def verify_price(arguments):
    index, price, edges, directions, resolution = arguments
    ctx.prec = 384
    degree = len(directions[0])
    vector, other = (probe_vector(d, degree, RATE, REFERENCE) for d in directions)
    tau1,tau2 = map(Q, price["tau"])
    rotation, tail = Q(price["rotation"]), Q(price["tail"])
    weights = tuple((Q(t), 1/Q(reciprocal)+tail) for t,reciprocal in price["annuli"])
    assert tau1 > 0 and tau2 >= 0 and tail > 0
    assert all(c < 1 for _,c in weights)
    second = other-enclose(rotation)*vector
    pivot = verify_annular_gram(RATE, degree, vector, tau1, weights, tail, True,
                                additional_penalties=((tau2,second),))
    _, constant = certify_price((RATE, RATE, edges, index, price, weights, Q(1),
                                True, True, (REFERENCE,directions),resolution))
    print("price", index, "radial pivot", float(pivot), "constant", float(constant), flush=True)
    return constant


def combine(data, constants):
    center = tuple(map(Q, data["center"]))
    halfwidth, reserve = Q(data["halfwidth"]), Q(data["reserve"])
    assert center == (Q("253666667/1000000000"), Q("35058333/250000000"))
    assert halfwidth == Q("419/20000") and reserve == Q(".000026")
    corners = label_corners([(u-halfwidth,u+halfwidth) for u in center])
    directions = {}
    for strip, constant in zip(data["strips"], constants[1:], strict=True):
        tau1,tau2 = map(Q, strip["tau"])
        assert tau2 == 0 and Q(strip["rotation"]) == 0
        e1,e2 = strip["eta"]
        assert e2[1] == 0 and (e2[0] == 0) != (e2[2] == 0)
        axis = int(e2[0] == 0)
        coefficient = Q(-e2[2] if axis else e2[0], SCALE)
        sign = 1 if coefficient > 0 else -1
        assert (axis, sign) not in directions
        bound = constant+max(tau1*squared(x)+sum(Q(v,SCALE)*u for v,u in zip(e1,x,strict=True))
                             for x in corners)
        directions[axis,sign] = (-reserve-bound)/coefficient
    second_intervals = [(directions[i,1],directions[i,-1]) for i in range(2)]
    assert all(lo < hi for lo,hi in second_intervals)
    main = data["main"]
    tau1,tau2 = map(Q, main["tau"])
    rotation = Q(main["rotation"])
    e1,e2 = [[Q(v,SCALE) for v in vector] for vector in main["eta"]]
    result = constants[0]+max(
        tau1*squared(x)+tau2*squared(tuple(v-rotation*u for u,v in zip(x,y,strict=True)))
        +sum(a*u+b*v for a,u,b,v in zip(e1,x,e2,y,strict=True))
        for x,y in product(corners,label_corners(second_intervals))
    )
    assert result < -reserve, result
    print("projected D875 cell", RATE, center, "halfwidth", halfwidth, "margin", float(-result),
          "conditional second moments", [(float(a),float(b)) for a,b in second_intervals], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    with lzma.open(RECEIPT, "rt") as source:
        data = json.load(source)
    assert Q(data["rate"]) == RATE and Q(data["probe_rate"]) == REFERENCE
    assert data["degree"] == 48
    record, = [rec for rec in json.loads(WITNESSES.read_text())["point_rank_one"]
               if Q(rec["rate"]) == REFERENCE]
    assert data["direction1"] == record["direction"]
    directions = tuple(map(tuple,(data["direction1"],data["direction"])))
    assert all(len(d) == data["degree"] and all(type(v) is int for v in d) for d in directions)
    edges = tuple(map(Q,data["edges"]))
    assert edges[0] == 1 and edges[-1] == 0 and all(a > b for a,b in zip(edges,edges[1:]))
    resolution = tuple(data["resolution"])
    jobs = [(i,p,edges,directions,resolution) for i,p in enumerate([data["main"],*data["strips"]])]
    if args.workers == 1:
        constants = list(map(verify_price, jobs))
    else:
        with ProcessPoolExecutor(args.workers) as pool:
            constants = list(pool.map(verify_price, jobs))
    combine(data, constants)


if __name__ == "__main__":
    main()
