"""Verify complete orthogonal cap slices for the D900 positive-low ray."""
import argparse
import json
import lzma
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

from flint import ctx

from check_three_cell_d900_angular_rank_one_0920 import ROOT, price_intercept
from check_three_cell_d900_joint_moment_0920 import R
from check_three_cell_d900_positive_corner_0920 import phases
from check_three_cell_d900_positive_corridor_0920 import (
    angular_difference, angular_features, angular_metric, diff, params,
    qvalue, radial_difference, rational_up,
)
from check_three_cell_d900_positive_radial_residual_0920 import means
from check_three_cell_d900_positive_ray_high_0920 import load_xz
from check_three_cell_d900_positive_upper_right_0920 import law_head, verified_radial_row
from check_three_cell_d900_rank_low_classifier_0920 import JointSupport
from check_three_cell_d900_southern_directional_0920 import inner_inverse, local, piecewise, qtail
from check_three_cell_radial_angular_price_band import SCALE
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord


SOUTH = tuple(map(Q, (".208", ".229", ".106", ".114")))
HEAD_LIMITS = (
    ((-1, 0, 0, 0), -SOUTH[0]),
    ((1, 0, 0, 0), SOUTH[1]),
    ((0, -1, 0, 0), -SOUTH[2]),
    ((0, 1, 0, 0), SOUTH[3]),
    ((0, 0, -1, 0), Q(0)),
    ((0, 0, 0, 1), Q(".14")),
    ((0, 0, Q(5, 9), -1), Q(".230")),
)


def axial_limit(data, normal, center):
    full_normal = (Q(0), Q(0), *normal)
    multipliers = tuple(map(Q, data["multipliers"]))
    balance = tuple(map(Q, data["balance"]))
    assert len(multipliers) == len(HEAD_LIMITS) and min(multipliers) >= 0
    residual = tuple(value - sum(m * v[i] for m, (v, _) in zip(
        multipliers, HEAD_LIMITS, strict=True))
        for i, value in enumerate(full_normal[:4])) + normal[2:]
    offset = sum(m * b for m, (_, b) in zip(multipliers, HEAD_LIMITS, strict=True))
    offset -= sum(a*b for a, b in zip(normal, center, strict=True))
    upper = (JointSupport(80, 144, 186).upper(residual, balance) + enclose(offset)).upper()
    assert upper < enclose(Q(data["upper"])) < enclose(Q(".103366"))
    print("full southern axial ceiling", float(upper), flush=True)


def metric_direction(theta, diagonal, normal):
    a, b = normal[:2]
    t = theta[1][1]
    inverse = ((2*a+b)/(3*t), (a+2*b)/(3*t),
               *(a/b for a, b in zip(normal[2:], diagonal, strict=True)))
    norm = sum(a*b for a, b in zip(normal, inverse, strict=True))
    assert norm > 0
    return tuple(x/norm for x in inverse)


def at_corner(P, h, normal, mu):
    f, g = local(P, h)
    p = tuple(a-enclose(mu*b) for a, b in zip(g, normal, strict=True))
    return f.upper(), inner_inverse(p, p, P).sqrt().upper()


def check_segment(geom, prices, prepared, normal, center, direction, labels, schedule):
    lo, hi, r0, r1 = map(Q, geom)
    assert Q(".069") <= lo < hi <= Q(".103366") and min(r0, r1) > 0
    p, q = (prices[label] for label in labels)
    P0, P1 = (prepared[label] for label in labels)
    theta, diagonal = P0[:2]
    assert P0[:2] == P1[:2]
    gram = 0 if labels[0] == labels[1] else (
        radial_difference(p, q) + sum(angular_difference(p, q))).lower()
    assert gram >= 0
    s0, s1 = (tuple(c + s*d for c, d in zip(center, direction, strict=True)) for s in (lo, hi))
    slope = tuple(b-a for a, b in zip(P0[2], P1[2], strict=True))
    corners = []
    for (x, y), pair in zip(product(SOUTH[:2], SOUTH[2:]), schedule, strict=True):
        h0 = (x, y, *s0)
        h1 = (x, y, *s1)
        f0, g0 = at_corner(P0, h0, normal, Q(pair[0]))
        f1, g1 = at_corner(P1, h1, normal, Q(pair[1]))
        D = tuple(b-a for a, b in zip(h0, h1, strict=True))
        K = (-qvalue(D, theta, diagonal) - sum(v*enclose(a) for a, v in
             zip(D, slope, strict=True)) - gram).upper()
        corners.append((f0, f1, g0, g1, K))
    upper = piecewise(corners, ((Q(0), r0), (Q(1), r1)))
    print("verified cap tube", float(lo), float(hi), "radii", float(r0), float(r1),
          "signed gain bound", float(upper), flush=True)
    return upper


def old_region_exclusions(h, law, theta, diagonal, near=False):
    old = load_xz("three_cell_d900_positive_upper_right_0920.json.xz")
    price = next(p for p in old["prices"] if p["first_scope_name"] == "full")
    old_ctr = tuple(map(Q, price["head_center"][2:]))
    tf = tuple(a - enclose(b) for a, b in zip(h[2:], old_ctr, strict=True))
    far = qtail(tf, theta, diagonal)
    assert far > enclose(Q(".00745" if near else ".01162")) > enclose(Q(".00459"))

    south = json.loads((ROOT/"three_cell_d900_southern_directional_0920.json").read_text())["south"]
    low = tuple(map(Q, south["center"]))
    u = tuple(a-enclose(b) for a, b in zip(h[2:], low, strict=True))
    v = tuple(enclose(a-b) for a, b in zip(old_ctr, low, strict=True))
    r, p = Q(".030"), Q(".037")
    C = qtail(u, theta, diagonal) - enclose(r*r)
    A = qtail(v, theta, diagonal) - enclose(p*p)
    B = qtail(tuple(a-b for a, b in zip(u, v, strict=True)), theta, diagonal)
    B -= qtail(u, theta, diagonal) + qtail(v, theta, diagonal) + enclose(2*r*p)
    a, b, c = (-rational_up(-x) for x in (A, B, C))
    t = max(Q(0), min(Q(1), -b/(2*a))) if a > 0 else Q(0)
    old_margin = min(c, a+b+c, a*t*t+b*t+c)
    assert old_margin > Q(".00015" if near else ".00251")

    packet = json.loads((ROOT/"three_cell_d900_observer_head_gate_0920.json").read_text())
    plane = [Q(0)]*16
    for i, j in packet["query"]["ineq_multipliers"]:
        assert 0 <= i < 32 and j > 0
        plane[i%16] += Q(-j if i<16 else j, 2**34)
    observer = sum(enclose(a)*b for a, b in zip(plane, h, strict=True))
    observer -= enclose(Q(packet["support_cap"]) + Q(packet["threshold"]))
    assert observer < enclose(Q("-.45" if near else "-.90"))
    if near:
        second = json.loads((ROOT/"three_cell_d900_southern_observer_0920.json").read_text())["plane"]
        lower = sum(enclose(Q(a))*b for a, b in zip(second["head_normal"], h, strict=True))
        lower -= enclose(Q(second["constant"]))
        assert lower < enclose(Q("-.0103"))
        assert h[0] < enclose(Q(".227"))
        print("near-law second observer expression", float(lower.upper()), flush=True)

    g = tuple(tuple(map(Q, r)) for r in price["template"])
    m, p = means(old["law"]), means(law)
    radial = [radial_difference(dict(price, template=x), dict(price, template=y))
              for x, y in ((m,g), (p,g), (p,m))]
    joint = radial.copy()
    for harmonic in (1, 2):
        x0 = angular_features(old["law"], harmonic)
        x1 = angular_features(law, harmonic)
        template = tuple(tuple(enclose(Q(k,SCALE)) for k in u)
                          for u in price["price"]["probes"][harmonic-1])
        for i, (x, y) in enumerate(((x0,template), (x1,template), (x1,x0))):
            joint[i] += angular_metric(tuple(map(Q,law["edges"])), diff(x,y), harmonic)
    for C,D,E in (radial,joint):
        assert C > 0 and C + D - E < 0
    print("attained width-law legacy right distance²", float(far.lower()),
          "moving south margin", float(old_margin), "observer margin", float(observer.upper()), flush=True)


def law_membership(law, segments, theta, diagonal, normal, center, direction, near=False):
    h = law_head(law)
    for a,b,x in zip(SOUTH[::2], SOUTH[1::2], h[:2], strict=True):
        assert enclose(a)<x<enclose(b)
    assert h[2] > 0 and h[3] < enclose(Q(".14"))
    assert enclose(Q(5,9))*h[2] - h[3] < enclose(Q(".230"))
    d = tuple(a-enclose(b) for a,b in zip(h[2:],center,strict=True))
    axial = sum(enclose(a)*b for a,b in zip(normal,d,strict=True))
    if near:
        far = load_xz("three_cell_d900_far_southern_cap_0920.json.xz")
        assert tuple(map(Q, far["normal"])) == (Q(0), Q(0), *normal)
        assert tuple(map(Q, far["center"][2:])) == center
        assert enclose(Q(".08527")) < axial < enclose(Q(".08528")) < enclose(Q(far["cap"]))
    else:
        assert enclose(Q(".09744")) < axial < enclose(Q(".09745"))
    w = tuple(a - axial*enclose(b) for a,b in zip(d,direction,strict=True))
    r2 = qtail(w,theta,diagonal)
    inside = []
    for geom in segments:
        lo,hi,r0,r1 = map(Q,geom)
        if enclose(lo) < axial < enclose(hi):
            radius = enclose(r0) + enclose((r1-r0)/(hi-lo))*(axial-enclose(lo))
            inside.append(r2<radius**2)
    assert any(inside)
    assert r2 < enclose(Q(".000180" if near else ".002128"))
    print("attained width-law axial coordinate", float(axial),
          "transverse norm²",float(r2.upper()),flush=True)
    old_region_exclusions(h,law,theta,diagonal,near)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = Path(__file__).resolve().parent
    parser.add_argument("--input", type=Path, default=source/"three_cell_d900_southern_cap_tube_0920.json.xz")
    parser.add_argument("--full-prices", action="store_true")
    args = parser.parse_args()
    with lzma.open(args.input, "rt") as f:
        data = json.load(f)
    ctx.prec = 500
    prices = data["prices"]
    ref = next(iter(prices.values()))
    theta = tuple(tuple(map(Q, v)) for v in ref["theta"])
    verified_radial_row(Q(ref["c"]), Q(ref["tail"]), theta)
    prepared = {}
    for key,p in prices.items():
        assert Q(p["rate"])==R and tuple(p["resolution"][2:])==(198,186,18)
        assert all(p[k] == ref[k] for k in ("rate","c","tail","theta","edges"))
        if args.full_prices:
            price_intercept(p,tuple(p["resolution"]))
        prepared[key] = params(p,phases(p))
    diagonal = prepared[next(iter(prices))][1]
    assert len(diagonal)==12 and min(diagonal)>0
    normal = tuple(map(Q,data["normal"]))
    center = tuple(map(Q,data["center"]))
    assert len(normal) == len(center) == 14
    direction = metric_direction(theta,diagonal,normal)
    axial_limit(data["axis_bound"],normal,center)
    intervals = data["segments"]
    reserve = Q(data["reserve"])
    assert reserve >= Q(".000200") and intervals
    for segment in intervals:
        ub = check_segment(segment["geometry"],prices,prepared,normal,center,direction,
                           segment["price_ids"],segment["multipliers"])
        assert ub < -reserve
    surplus = verify_d900_piecewise_chord(Q(".0010090"),reserve)
    print("same-profile chord strict surplus",float(surplus),flush=True)
    geometries = [segment["geometry"] for segment in intervals]
    for key in ("law", "near_law"):
        law_membership(data[key],geometries,theta,diagonal,normal,center,direction,near=(key=="near_law"))


if __name__=="__main__":
    main()
