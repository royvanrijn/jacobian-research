"""Replay weighted angular variance prices for joint .920 moment regions."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from fractions import Fraction as Q
from itertools import product
from math import factorial
from pathlib import Path

from flint import arb, ctx

import check_three_cell_d900_corner_head_support as HEAD
from check_three_cell_d900_two_phase_west_head_0920 import verify_cover

from check_three_cell_d900_joint_moment_0920 import R, affine, complete, directions
import check_three_cell_d900_exterior_0890 as earlier
from check_three_cell_d900_joint_moment_band import R0, chord
from check_three_cell_d900_single_price_obstruction_0920 import head, head_edges, parse_width
from check_three_cell_radial_angular_price_band import SCALE
from check_three_cell_radial_angular_price_secants import angular_row_mass, certify_price
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_sharp_angular_diagonal import sharp_rows
from check_three_cell_scaled_hermite_chord import (
    verify_curvature, verify_quadratic_cap, verify_scaled_chord,
)

ROOT = Path(__file__).resolve().parent
INPUT = ROOT/"three_cell_d900_angular_variance_0920.json"
LAW = ROOT/"three_cell_d900_width_graph_obstruction_0920.json"
OLD_HEAD = ROOT/"three_cell_d900_recenter_0920_balanced.json"
ALPHA = 1 - R*R
CURVATURE = Q("7.5")
WEST_HEAD = ROOT/"three_cell_d900_two_phase_west_head_0920.json"
WEST_PRICE = ROOT/"three_cell_d900_two_phase_west_price_0920.json"
WEST_RESERVE = Q(".00227")


def vectors(rows):
    return tuple(tuple(map(Q, row)) for row in rows)


def replay_price(packet):
    assert Q(packet["rate"]) == R
    edges = tuple(map(Q, packet["edges"]))
    assert edges[0] == 1 and edges[-1] == 0
    assert all(a > b for a,b in zip(edges, edges[1:]))
    template = vectors(packet["template"])
    assert len(template) == len(edges)-1 and template[-1] == (0,0,0)
    assert all(len(row) == 3 and sum(row) == 0 for row in template)
    masses = tuple(a-b for a,b in zip(edges, edges[1:]))
    assert all(sum(a*b for a,b in zip(masses,col,strict=True)) == 0
               for col in zip(*template,strict=True))
    price = packet["price"]
    assert len(price["eta"]) == 2 and all(len(row) == 3 for row in price["eta"])
    phase_price = tuple(tuple(row) for row in packet["phase_price"])
    theta = vectors(packet["theta"])
    assert len(theta) == 2 and all(len(row) == 2 for row in theta)
    assert theta[0][1] == theta[1][0]
    assert theta[0][0] > 0 and theta[0][0]*theta[1][1] > theta[0][1]**2
    coeff = directions()
    schedule = ((Q(0), Q(packet["c"])),)
    ctx.prec = 780
    completion = complete(R, coeff, sharp_rows(R,True), price, theta, schedule,
                          edges, template, Q(packet["tail"]))
    resolution = tuple(packet["resolution"])
    assert len(resolution) == 5
    _, bound = certify_price((R,R,edges,0,price,schedule,Q(1),True,True,
                              (Q(1),coeff),resolution),
                             radial_residual=completion,
                             angular_gap=(ALPHA,phase_price))
    assert bound <= Q(packet["intercept"]), (float(bound),packet["intercept"])
    return theta, phase_price


def verified_first_box():
    source = json.loads(OLD_HEAD.read_text())["head"]
    xa,xb,ya,yb = map(Q,(".172",".201",".166",".196"))
    T = ((xa,ya),(xb,ya),(xb,yb),(xa,yb))
    assert T == vectors(source["first"])
    assert sum(a*a for a in directions()[1]) < 1
    W = tuple((Q(a), Q(b)) for a,b in ((-1,-1),(1,-1),(1,1),(-1,1)))
    for row in source["support"]:
        normal, eta, xi = [tuple(map(Q,row[k])) for k in ("v","eta","xi")]
        value = Q(row["value"])
        upper,_ = HEAD.bound(normal,eta,xi,T)
        assert upper < enclose(value)
        W = HEAD.clip(W,normal,value)
    assert W == vectors(source["second"])
    return T,W


def replay_top_projection(first, second):
    T,W = verified_first_box()
    to_xy = lambda u: (u[0], -u[2])
    assert T == tuple(map(to_xy,first))
    W = HEAD.clip(W,(Q(0),Q(-1)),Q("-.255"))
    W = HEAD.clip(W,(Q(-1),Q(0)),Q(0))
    assert W == tuple(map(to_xy,second))


def replay_law_membership(first, second, boxes, order):
    record = json.loads(LAW.read_text())
    assert Q(record["rate"]) == R
    edges = tuple(map(Q,record["edges"]))
    assert edges[0] == 1 and edges[-1] == 0
    assert all(a > b for a,b in zip(edges,edges[1:]))
    law = [tuple((Q(w),tuple(map(Q,p))) for w,p in ring)
           for ring in record["laws"]]
    for ring in law:
        assert sum(w for w,_ in ring) == 1
        assert all(w > 0 and len(p) == 3 and sum(p) == 1 and min(p) > 0
                   for w,p in ring)
    means = parse_width([[sum(w*p[i] for w,p in ring) for i in range(3)]
                         for ring in law],edges)
    coords = head(means,head_edges(edges))
    assert len(coords) == 4
    for a,V in zip((coords[:2],coords[2:]),(first,second),strict=True):
        for coordinate,i,sign in zip(a,(0,2),(1,-1),strict=True):
            values = [sign*v[i] for v in V]
            assert enclose(min(values)) < coordinate < enclose(max(values))
        a,b = sorted({v[0] for v in V})
        l,u = sorted({-v[2] for v in V})
        assert set(V) == {(x,y-x,-y) for x,y in product((a,b),(l,u))}

    d = enclose(1-R*R)
    rr = enclose(R)
    ends = [-enclose(edge).log()/d for edge in edges[:-1]]
    for m in range(1,len(boxes)//3+1):
        sb = enclose(Q(m,3)).sin_pi()
        profiles = [[sum(enclose(w)*((m*enclose(p[i])).sin_pi()-sb)
                         for w,p in ring) for ring in law] for i in range(3)]
        average = [arb(0) for _ in range(3)]
        for n in range(m,order+1,2):
            a = 1+arb(n)/2
            g = a.gamma()
            tails = [t.gamma_upper(a)/g for t in ends]+[arb(0)]
            masses = [u-v for u,v in zip(tails,tails[1:])]
            energy = 2*d*rr**n*g*g/(factorial((n-m)//2)*factorial((n+m)//2))
            energy /= (m*arb.pi())**2
            for i,phase in enumerate(profiles):
                average[i] += energy*sum(u*v for u,v in zip(phase,masses,strict=True))
        mass = angular_row_mass(R,order,m)
        for v,(lo,hi) in zip(average,boxes[3*(m-1):3*m],strict=True):
            assert enclose(lo) < v/mass < enclose(hi)


def price_region(packet, theta, phase_price):
    first, second = [vectors(packet[key]) for key in ("first","second")]
    assert first and second
    assert all(len(x) == 3 and sum(x) == 0 for x in first + second)
    outside = enclose(affine(product(first,second),packet["price"],theta))
    boxes = vectors(packet["phase_bounds"])
    assert len(boxes) == 3*len(phase_price)
    assert all(len(box) == 2 and box[0] < box[1] for box in boxes)
    if packet["name"] == "top-phase":
        replay_top_projection(first,second)
    else:
        assert packet["name"] == "width-law-neighborhood"
        replay_law_membership(first,second,boxes,packet["resolution"][3])
    for m,prices in enumerate(phase_price,1):
        mass = angular_row_mass(R,packet["resolution"][3],m)
        costs = sum(max(ALPHA*a*a+Q(pr,SCALE)*a for a in b)
                    for pr,b in zip(prices,boxes[3*(m-1):3*m],strict=True))
        outside += mass*enclose(costs)
    bound = enclose(Q(packet["intercept"])) + outside
    reserve = Q(packet["reserve"])
    assert bound < -enclose(reserve), bound
    # The moment conditions refer to fixed probes at .920 for the whole band.
    # At .892, the same profiles satisfy the canonical exterior comparison.
    assert min(row[0] for row in first) > Q(".0259")
    debit = CURVATURE*(R-R0)**2/2
    assert debit == Q(".00294") < reserve
    print(packet["name"],".920 gain upper",bound.upper().str(14),
          "same-profile right reserve",float(reserve-debit),flush=True)


def replay_west():
    packet = json.loads(WEST_PRICE.read_text())
    state = json.loads(WEST_HEAD.read_text())
    assert packet["diagonal_order"] == packet["resolution"][3]
    assert Q(packet["alpha"]) == ALPHA and len(packet["phase_price"]) == 2
    replay_price(packet)
    outside = verify_cover(state,packet)
    upper = Q(packet["intercept"]) + outside
    assert upper < -WEST_RESERVE
    # The first physical moment satisfies x1 >= .172, so .892 is strict.
    # Only the right reserve is needed in the squared-rate chord.
    assert min(Q(v[0]) for v in state["head_support"]["first"]) > Q(".0259")
    cap = Q(9,5)
    verify_quadratic_cap()
    verify_curvature(R0,R,cap,1024)
    surplus = verify_scaled_chord(R0,R,Q(0),WEST_RESERVE,cap)
    print("whole west .920 gain upper",float(upper),
          "same-profile scaled chord surplus",float(surplus),flush=True)


def replay_balanced_left(workers=1):
    """Reuse the complete .892 tree on the portion meeting the first box."""
    data = earlier.load(ROOT/"three_cell_d900_exterior_0892.json.xz")
    assert Q(data["later"]) == R0 and Q(data["target"]) == R0
    xlo,xhi,ylo,yhi = map(Q,(".172",".201",".166",".196"))
    cuts = (((-1,0),-xlo),((1,0),xhi),((0,-1),-ylo),((0,1),yhi))
    X,Y = earlier.CAPS
    assert 0 < xlo < xhi < min(X,2*ylo)
    assert 0 < ylo < yhi < min(Y,2*xlo)

    def intersect(polygon):
        for normal,bound in cuts:
            if polygon:
                polygon = HEAD.clip(polygon,normal,bound)
        return polygon

    inner = set(data["inner"])
    outer = {path:(right,method) for path,left,right,method,*_ in data["outer"]}
    leaves = inner|outer.keys()
    ancestors = {path[:i] for path in leaves for i in range(1,len(path))}
    assert not inner.intersection(outer) and not leaves.intersection(ancestors)
    clipped = []

    def visit(path,triangle):
        polygon = intersect(triangle)
        if not polygon:
            return
        if path in ancestors:
            for i,child in enumerate(earlier.subdivide(triangle)):
                visit(path+str(i),child)
            return
        recipe,method = outer[path]
        assert method == "full" and type(recipe) is int
        kind,index = data["recipes"][recipe]
        assert kind == "raw"
        clipped.append((index,polygon))

    origin = (Q(0),Q(0))
    visit("0",(origin,(X,X/2),(X,Y)))
    visit("1",(origin,(X,Y),(Y/2,Y)))
    indices = sorted({i for i,_ in clipped})
    assert len(clipped) == 11 and indices == [14,36,37,39,49]
    jobs = [(R0,data["raw"][i]) for i in indices]
    if workers == 1:
        bounds = list(map(earlier.evaluate,jobs))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            bounds = list(pool.map(earlier.evaluate,jobs))

    bank = dict(zip(indices,bounds,strict=True))
    largest = None
    for i,polygon in clipped:
        record = data["raw"][i]
        tau = Q(record["tau"])
        assert tau > 0
        eta = sorted(Q(a,SCALE) for a in record["price"]["eta"])
        for x,y in polygon:
            b = (x,y-x,-y)
            bound = bank[i] + tau*sum(q*q for q in b) + sum(
                a*q for a,q in zip(eta,b,strict=True))
            largest = bound if largest is None else max(largest,bound)
    reserve = Q(".000699")
    assert largest is not None and largest < -reserve
    print("clipped .892 first-box reserve",float(-largest),flush=True)
    return reserve


def replay_upper(region, workers=1):
    name = f"three_cell_d900_two_phase_{region}"
    packet = json.loads((ROOT/f"{name}_price_0920.json").read_text())
    state = json.loads((ROOT/f"{name}_head_0920.json").read_text())
    assert state["region"] == region and region in ("top","apex")
    assert packet["diagonal_order"] == packet["resolution"][3]
    assert Q(packet["alpha"]) == ALPHA and len(packet["phase_price"]) == 2
    replay_price(packet)
    outside = verify_cover(state,packet)
    upper = Q(packet["intercept"]) + outside
    if region=="top":
        left,right = replay_balanced_left(workers),Q(".000538")
    else:
        assert min(Q(v[0]) for v in state["head_support"]["first"]) > Q(".0259")
        left,right = Q(0),Q(".00420")
    assert upper < -right
    cap = Q(9,5)
    verify_quadratic_cap()
    verify_curvature(R0,R,cap,1024)
    surplus = verify_scaled_chord(R0,R,left,right,cap)
    print("whole",region,".920 gain upper",float(upper),
          "same-profile scaled chord surplus",float(surplus),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=INPUT)
    parser.add_argument("--case", choices=("west","top","apex","top-phase","width-law-neighborhood"))
    parser.add_argument("--workers",type=int,default=5)
    args = parser.parse_args()
    assert 1 <= args.workers <= 5
    if args.case in (None,"west"):
        replay_west()
        if args.case == "west":
            return
    for region in ("top","apex"):
        if args.case in (None,region):
            replay_upper(region,args.workers)
            if args.case==region:
                return
    packets = json.loads(args.input.read_text())
    if args.case is not None:
        packets = [packet for packet in packets if packet["name"] == args.case]
        assert len(packets) == 1
    assert packets
    chord()
    for packet in packets:
        price_region(packet,*replay_price(packet))


if __name__ == "__main__":
    main()
