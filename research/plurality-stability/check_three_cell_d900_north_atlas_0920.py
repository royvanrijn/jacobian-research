'''Replay the closed D900 north rectangle and every feasible second head.'''
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from itertools import permutations, product
from pathlib import Path

from flint import arb, ctx

from check_three_cell_d900_adaptive_price_cover_0920 import (
    Q, RECEIPT, R, SCHUR_PENALTY, SOURCE, matrix, radial_data, read, upper_price,
)
from check_three_cell_d900_corner_head_support import clip, integral_upper, physical, tvalue
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import verify_no_left_uniform_margin

INPUT = Path(__file__).with_name("three_cell_d900_north_atlas_0920.json.xz")
NORTHEAST_INPUT = Path(__file__).with_name("three_cell_d900_northeast_0920.json.xz")
NORTHWEST_INPUT = Path(__file__).with_name("three_cell_d900_northwest_0920.json.xz")
FIRST = ((Q(".160"), Q(".231")), (Q(".196"), Q(".21035")))
NORTHEAST = ((Q(".231"), Q(".3076")), (Q(".196"), Q(".21035")))
NORTHWEST = ((Q(".098"), Q(".160")), (Q(".196"), Q(".21035")))
RIGHT = Q(".001568")
STEP = Q(".024")
PERMUTATIONS = tuple(permutations(range(3)))


def conditional_support(first_vertices, v, eta, xi):
    """Support as an integral of the largest of three label scores."""
    polynomials = []
    norm_sum = Q(0)
    for (a, b), balance in zip(
        ((-eta[0], v[0]), (Q(0), Q(0)), (eta[1], -v[1])), xi, strict=True,
    ):
        poly, norm = tvalue((a, b))
        polynomials.append((poly[0]-balance, *poly[1:]))
        norm_sum += norm
    integral, _ = integral_upper(polynomials)
    tail = enclose(norm_sum)*arb(-20).exp()+enclose(max(map(abs, xi)))*arb(-40).exp()
    return integral + tail + enclose(max(sum(e*x for e,x in zip(eta, p, strict=True))
                                         for p in first_vertices) + sum(xi)/3)


def second_polygon(cuts, first=FIRST):
    """Reconstruct a rational outer polygon for the conditional second head."""
    # The second physical probe has degree-zero coefficient zero.
    assert sum(q*q for q in physical()[1]) < 3
    # By the quota and Cauchy–Schwarz, either signed label moment has size <1.
    polygon = ((-Q(1),-Q(1)),(Q(1),-Q(1)),(Q(1),Q(1)),(-Q(1),Q(1)))
    vertices = tuple(product(*first))
    for raw in cuts:
        v, eta, xi = (tuple(map(Q, raw[k])) for k in ("v", "eta", "xi"))
        cap = Q(raw["cap"])
        assert len(v) == len(eta) == 2 and len(xi) == 3 and any(v)
        assert conditional_support(vertices, v, eta, xi) < enclose(cap)
        polygon = clip(polygon, v, cap)
        assert polygon
    return polygon


def subdivisions(polygon, first=FIRST):
    axes = []
    counts, step = ((8, 2), Q(".016")) if first == NORTHWEST else ((4, 2), STEP)
    for (a,b), count in zip(first,counts,strict=True):
        axes.append([a+(b-a)*i/count for i in range(count+1)])
    for k in range(2):
        a,b = min(v[k] for v in polygon),max(v[k] for v in polygon)
        grid = [j*step for j in range(a//step+1,b//step+1) if j*step<b]
        axes.append([a,*grid,b])
    for xb,yb,ub,vb in product(*(zip(axis,axis[1:]) for axis in axes)):
        region = polygon
        for direction, cap in (((-1,0),-ub[0]),((1,0),ub[1]),((0,-1),-vb[0]),((0,1),vb[1])):
            if region:
                region = clip(region,direction,cap)
        if region:
            yield tuple((*a,*b) for a,b in product(product(xb,yb),region))


def validate_vertices(polygon, prices, witnesses, first=FIRST):
    all_cells = tuple(subdivisions(polygon, first))
    assert len(all_cells) == len(witnesses) > 0
    theta = matrix(SCHUR_PENALTY)
    top = -arb(1)
    for vertices, (index,order) in zip(all_cells,witnesses,strict=True):
        assert 0 <= index < len(prices) and 0 <= order < len(PERMUTATIONS)
        perm = PERMUTATIONS[order]
        c, eta = prices[index]
        for x,y,u,v in vertices:
            beta = matrix(((x,y-x,-y),(u,v-u,-v)))
            tb = theta * beta
            upper = c+sum(beta[j,i]*(tb[j,i]+eta[j,perm[i]]) for j,i in product(range(2),range(3)))
            assert upper < enclose(-RIGHT), (index, order, x,y,u,v,float(upper))
            top = max(top,upper.upper())
    print("first rectangle",first,len(all_cells),"cells, gain at .920 <",top.str(14),flush=True)
    return top


def packets_and_prices(source, data):
    ray = {p["name"]:p for p in read(RECEIPT)["prices"]}
    packets = []
    for item in data["prices"]:
        if isinstance(item,str):
            item = ray[item]
        assert set(item) == {"name","price","radial_template","theta","intercept"}
        packets.append({**source, **item})
    assert packets
    return packets


def verify_joint_support():
    eta = (Q(0), Q(-232543865, 16777216))
    xi = (Q(-110161313, 16777216), Q(-110161313, 16777216), Q(0))
    anchor = ((Q(0), Q(".18525")),)
    upper = conditional_support(anchor, (Q(0), Q(-3)), eta, xi)
    assert upper < enclose(-3 * Q(".01443"))
    print("Joint y support at the anchor", upper.str(14), flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    region = parser.add_mutually_exclusive_group()
    region.add_argument("--northeast", action="store_true", help="replay the adjoining eastern rectangle")
    region.add_argument("--northwest", action="store_true", help="replay the adjoining western rectangle")
    parser.add_argument("--jobs", type=int, default=1)
    region.add_argument("--support-only", action="store_true", help="replay the affine support between heads")
    options = parser.parse_args()
    source = read(SOURCE)
    verify_joint_support()
    if options.support_only:
        return
    first, replay = (NORTHEAST, NORTHEAST_INPUT) if options.northeast else (FIRST, INPUT)
    if options.northwest:
        first, replay = NORTHWEST, NORTHWEST_INPUT
    data = read(replay)
    packets = packets_and_prices(source,data)
    if options.jobs == 1:
        for packet in packets:
            upper_price(packet)
    else:
        with ProcessPoolExecutor(max_workers=options.jobs) as pool:
            list(pool.map(upper_price,packets))
    ctx.prec = 500
    prices, _, _ = radial_data(packets, source, ())
    polygon = second_polygon(data["support"], first)
    top = validate_vertices(polygon,prices,data["witnesses"], first)
    assert top < enclose(Q(data["gain_upper"]))
    assert first[0][0] > Q(".0259")
    debit = verify_no_left_uniform_margin(Q(".892"), R, RIGHT)
    print("pointwise-left chord debit",debit.str(14),flush=True)


if __name__ == "__main__":
    main()
