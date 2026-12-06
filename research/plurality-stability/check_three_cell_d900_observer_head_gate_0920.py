"""Verify a head-only gate for a shared .920 residual charge."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

from flint import ctx

from check_three_cell_d900_angular_rank_one_0920 import price_intercept
from check_three_cell_d900_joint_observer_support import ObserverSupport
from check_three_cell_d900_positive_ray_high_0920 import load_xz
from check_three_cell_d900_positive_upper_right_0920 import SCOPES, law_head, tail_ellipsoid_upper
from check_three_cell_d900_shared_price_residual import high_price_inputs, paired
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord


SOURCE=Path(__file__).resolve().parent


def read(name):
    return json.loads((SOURCE/name).read_text())


def affine_gate(query, support):
    """Turn a conditioned support multiplier vector into a global head plane."""
    expected=(Q(0),)*16+(Q(-1),Q(0))
    assert tuple(map(Q,query["direction"]))==expected
    v=list(expected)
    for k,j in query["ineq_multipliers"]:
        assert 0<=k<32 and j>0
        v[k%16]+=Q(-j if k<16 else j,2**34)
    xi=tuple(map(Q,query["balance_multipliers"]))
    upper=support.upper(v,xi)
    den=2**42
    cap=Q(int((upper*den).ceil().unique_fmpz())+1,den)
    assert upper<enclose(cap)
    return tuple(v[:16]),cap


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-price",action="store_true")
    args=parser.parse_args()
    ctx.prec=300
    packet=read("three_cell_d900_observer_head_gate_0920.json")
    probes=read("three_cell_d900_shared_price_residual_inputs.json")
    enclosure=read("three_cell_d900_shared_price_residual_enclosures.json")
    prices=high_price_inputs()
    inputs=(probes["top_right"],probes["low_y"])
    assert json.dumps(paired(*inputs,packet["polar"]))==json.dumps(enclosure)
    support=ObserverSupport(packet["width_order"],packet["radial_order"],packet["polar"],inputs,prices[0])
    head_plane,verified_cap=affine_gate(packet["query"],support)
    cap=Q(packet["support_cap"])
    assert verified_cap<=cap
    threshold=Q(packet["threshold"])
    assert threshold==Q(".0124")
    norm_upper=Q(enclosure["gram_upper"][0][0])
    assert norm_upper>0
    reference=load_xz("three_cell_d900_positive_upper_right_0920.json.xz")
    anchor=law_head(reference["law"])
    assert sum(enclose(a)*b for a,b in zip(head_plane,anchor,strict=True))>enclose(cap+threshold)
    print("observer response lower at balanced anchor",
          float((sum(enclose(a)*b for a,b in zip(head_plane,anchor,strict=True))-enclose(cap)).lower()),
          flush=True)
    print("exact head plane",list(map(str,head_plane)),"cap",str(cap),"required projection",
          str(cap+threshold),flush=True)

    for k,(record,price) in enumerate(zip(packet["right_endpoint_scopes"],prices[8:],strict=True),8):
        name=record["name"]
        assert price["first_scope_name"]==name
        keys,bl,br=SCOPES[name]
        domain=tuple(map(Q,keys))
        assert domain==tuple(map(Q,price["first_scope"]))
        radius=Q(record["radius_squared"])
        if args.full_price:
            price_intercept(price,tuple(price["resolution"]))
        center_upper=Q(enclosure["directions"][0]["centers"][k][1])
        assert threshold>center_upper
        charge=(threshold-center_upper)**2/norm_upper
        upper=(tail_ellipsoid_upper(price,domain,radius)-enclose(charge)).upper()
        assert upper<enclose(-Q(br)),upper
        chord=verify_d900_piecewise_chord(Q(bl),Q(br))
        print(name,"squared radius",str(radius),"minimum charge",float(charge),
              "directed .920 upper",float(upper),"strict chord surplus",float(chord),flush=True)


if __name__=="__main__":
    main()
