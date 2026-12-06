"""Verify the sharper angular-head price on the complete negative-ray tree."""
import argparse
from fractions import Fraction as Q
import json
import lzma
from math import factorial
from pathlib import Path

from flint import arb, ctx

import check_three_cell_d900_corner_head_support as HEAD
import check_three_cell_d900_rank_low_classifier_0920 as COVER
from check_three_cell_angular_radial_rank_cap import ROWS, verify_rank_cap
from check_three_cell_d900_angular_rank_one_0920 import price_intercept
from check_three_cell_d900_joint_moment_0920 import R
from check_three_cell_radial_angular_price_band import SCALE
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord
from three_cell_radial_angular_rank_probe import make_rank_probe


ROOT = Path(__file__).resolve().parent
RESERVE = Q(".000900")
ORDER = 186


def geometry(state):
    assert state["region"] == "ray-negative"
    geo = json.loads((ROOT/"three_cell_d900_recenter_0920_ray.json").read_text())
    first = tuple(COVER.parse(v) for v in geo["head"]["first"])
    assert first == tuple(COVER.parse(v) for v in
                          ((".208",".106"),(".229",".106"),(".229",".125"),(".208",".125")))
    assert COVER.parse(geo["normal"]) == (Q("-5/9"),Q(1))
    assert Q(geo["cap"]) == Q("-.230")
    lines = [(COVER.parse(v+(0,)*12),Q(cap)) for v,cap in (
        ((1,0,0,0),".229"),((-1,0,0,0),"-.208"),((0,1,0,0),".125"),((0,-1,0,0),"-.106"),
        ((0,0,"5/9",-1),".230"),((0,0,1,0),0))]
    lower_bound_verified = False
    for row in geo["head"]["support"]:
        direction, eta, xi = (COVER.parse(row[k]) for k in ("v","eta","xi"))
        cap = Q(row["value"])
        upper,_ = HEAD.bound(direction,eta,xi,first)
        assert upper < enclose(cap)
        lines.append(((Q(0),Q(0))+direction+(Q(0),)*12,cap))
        if direction == (0,-1) and cap < Q(".230"):
            lower_bound_verified = True
    assert lower_bound_verified
    assert tuple(lines) == tuple((COVER.parse(v),Q(cap)) for v,cap in state["base_queries"])
    return tuple(lines)


def reconstruct_boxes(state, axes, support, base):
    den = state["dual_scale"]
    root_lo, root_hi = map(COVER.parse,state["verified_root"])
    assert len(root_lo) == len(root_hi) == len(axes) == len(state["axis_receipts"]) == 16
    for j,(neg,pos) in enumerate(state["axis_receipts"]):
        assert root_lo[j] < root_hi[j]
        assert COVER.parse(neg["direction"]) == tuple(-v for v in axes[j])
        assert COVER.parse(pos["direction"]) == axes[j]
        assert COVER.replay_query(support,neg,base,den) <= enclose(-root_lo[j])
        assert COVER.replay_query(support,pos,base,den) <= enclose(root_hi[j])
    return split_boxes(state)[0]


def split_boxes(state):
    boxes = {0:tuple(map(COVER.parse,state["verified_root"]))}
    all_boxes = dict(boxes)
    for parent,left,right,index,point in state["cut_history"]:
        lo,hi = boxes.pop(parent)
        boundary = Q(point)
        assert lo[index] < boundary < hi[index]
        newlo,newhi = list(lo),list(hi)
        newlo[index] = newhi[index] = boundary
        assert left != right and left not in all_boxes and right not in all_boxes
        boxes[left] = lo,tuple(newhi)
        boxes[right] = tuple(newlo),hi
        all_boxes[left],all_boxes[right] = boxes[left],boxes[right]
    assert set(boxes) == {cell["id"] for cell in state["frontier"]}
    assert len(boxes) == len(state["frontier"]) == 442
    return boxes,all_boxes


def template_centers(price):
    """The two exact rank responses of the step tests in the original price."""
    edges = COVER.parse(price["edges"])
    d = 1-R*R
    times = [-enclose(s).log()/enclose(d) for s in edges[:-1]]
    centers = []
    for m,table in enumerate(price["price"]["probes"][:2],1):
        row = [arb(0)]*len(times)
        scale = 2/(m*arb.pi())**2
        for n in range(m,ORDER+1,2):
            shape = 1+arb(n)/2
            gamma = shape.gamma()
            masses = [t.gamma_upper(shape)/gamma for t in times]+[arb(0)]
            coefficient = scale*enclose(d*R**n)*gamma**2/(factorial((n-m)//2)*factorial((n+m)//2))
            row = [a+coefficient*(s-t) for a,s,t in zip(row,masses[:-1],masses[1:],strict=True)]
        probe = make_rank_probe(R,ORDER,m,sum(row),edges)
        column_coefficients = [a-probe.center_coefficient*b for a,b in
                               zip(probe.masses,row,strict=True)]
        centers.extend(sum(a*arb(x)/SCALE for a,x in zip(column_coefficients,col,strict=True))
                       for col in zip(*table,strict=True))
    assert len(centers) == 6
    return tuple(centers)


def sharper_quadratic(ell, diag, price):
    assert diag[10:] == (Q(1),)*6
    entries = json.loads((ROOT/"three_cell_angular_radial_rank_one.json").read_text())
    with ctx.workprec(900):
        for entry in entries:
            if Q(entry["rate"]) == R:
                verify_rank_cap(entry)
    ratio = tuple(Q(ROWS[R,m][0][2]) for m in (1,2) for _ in range(3))
    centers = template_centers(price)
    rounded = tuple(Q(round(float(c.mid())*10**10),10**10) for c in centers)
    errors = tuple(abs(c-enclose(q)).upper() for c,q in zip(centers,rounded,strict=True))
    linear = ell[:10]+tuple(p+2*(1-f)*c for p,f,c in zip(ell[10:],ratio,rounded,strict=True))
    constant = -sum((1-f)*c*c for f,c in zip(ratio,rounded,strict=True))
    return diag[:10]+ratio, linear, constant, rounded, errors


def leaf_constraints(base, axes, lo, hi):
    return base+tuple(zip(axes,hi,strict=True))+tuple(
        (tuple(-a for a in v),-l) for v,l in zip(axes,lo,strict=True))


def sharper_leaf_upper(support, cell, axes, lo, hi, base, den, price, sharper):
    diag, ell, fixed, centers, errors = sharper
    constraints = leaf_constraints(base,axes,lo,hi)
    query = dict(cell["query"])
    query["direction"] = list(map(str,tuple(p+sum(d*(l+u)*a[j] for d,l,u,a in
                                      zip(diag,lo,hi,axes,strict=True))
                                    for j,p in enumerate(ell))))
    c = fixed-sum(d*l*u for d,l,u in zip(diag,lo,hi,strict=True))
    center_error = sum(enclose(1-f)*e*(enclose(2*max(abs(l-r),abs(u-r)))+e)
                       for f,l,u,r,e in zip(diag[10:],lo[10:],hi[10:],centers,errors,strict=True))
    return (COVER.replay_query(support,query,constraints,den)
            +enclose(c+Q(price["intercept"]))+center_error).upper()


def load_inputs():
    with lzma.open(ROOT/"three_cell_d900_rank_ray_head_0920.json.xz","rt") as source:
        state = json.load(source)
    price = json.loads((ROOT/"three_cell_d900_rank_ray_price_0920.json").read_text())
    return state,price


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-price",action="store_true")
    args = parser.parse_args()
    state,price = load_inputs()
    assert state["diagonal_order"] == price["resolution"][3] == ORDER
    assert Q(price["rate"]) == R
    if args.full_price:
        price_intercept(price,tuple(price["resolution"]))
    ctx.prec = 420
    base = geometry(state)
    axes,diag,ell = COVER.verify_quadratic(state,price)
    support = COVER.JointSupport(state["width_order"],state["radial_order"],ORDER)
    assert all(x>=probe.alpha for i,probe in enumerate(support.rank) for x in diag[4+3*i:7+3*i])
    boxes = reconstruct_boxes(state,axes,support,base)
    den = state["dual_scale"]
    sharper = sharper_quadratic(ell,diag,price)
    closed = []
    for cell in state["frontier"]:
        index = cell["id"]
        lo,hi = boxes[index]
        upper = sharper_leaf_upper(support,cell,axes,lo,hi,base,den,price,sharper)
        if upper < enclose(-RESERVE):
            closed.append(index)
    assert sorted(closed) == state["closed"] and len(closed) == 209
    surplus = verify_d900_piecewise_chord(Q(".000126126"),RESERVE)
    print("Negative ray, directed closed leaves",len(closed),"remaining",len(boxes)-len(closed),
          "normalized chord surplus",float(surplus),flush=True)


if __name__ == "__main__":
    main()
