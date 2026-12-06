"""Verify the recentered .920 central head ellipsoid."""

import argparse
from fractions import Fraction as Q
import json
import lzma
from pathlib import Path

from flint import ctx
from check_three_cell_d900_angular_rank_one_0920 import ROOT,angular_row_mass
from check_three_cell_d900_angular_variance_0920 import replay_price
from check_three_cell_d900_central_template_hull_0920 import normalize_head
from check_three_cell_d900_joint_moment_0920 import R
from check_three_cell_d900_positive_ray_high_0920 import inverse
from check_three_cell_d900_two_phase_west_head_0920 import parse,verify_quadratic
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord


def verify(packet,full_price=True):
    p=packet["price"]
    center=parse(packet["center"])
    radius=Q(packet["radius"])
    multiplier=Q(packet["normal_multiplier"])
    assert Q(p["rate"])==R and Q(p["alpha"])==1-R**2
    assert p["diagonal_order"]==p["resolution"][3]==186
    assert radius==Q(".0108") and multiplier>=0
    assert len(center)==10
    west=json.loads((ROOT/"three_cell_d900_two_phase_west_price_0920.json").read_text())
    source=json.loads((ROOT/"three_cell_d900_two_phase_west_head_0920.json").read_text())
    assert p["theta"]==west["theta"] and p["alpha"]==west["alpha"]
    T,weights,_,_,_=verify_quadratic(source,west)
    Ti=inverse(T)
    if full_price:
        replay_price(p)

    ctx.prec=350
    d=tuple(map(enclose,weights))
    M=tuple(angular_row_mass(R,186,m)for m in (1,2))
    assert all(enclose(Q(p["alpha"]))*mass<=v for j,mass in enumerate(M)for v in d[4+3*j:7+3*j])
    h=tuple(enclose(Q(a-b,2**24))for row in p["price"]["eta"]for a,b in zip(row[:-1],row[1:],strict=True))
    h+=tuple(enclose(Q(a,2**24))*mass for mass,pr in zip(M,p["phase_price"],strict=True)for a in pr)
    ell=tuple(sum(h[i]*enclose(Ti[i][j])for i in range(10))for j in range(10))
    c=tuple(enclose(sum(a*b for a,b in zip(row,center,strict=True)))for row in T)
    value=enclose(Q(p["intercept"]))+sum(v*z+a*z*z for v,a,z in zip(ell,d,c,strict=True))
    grad=tuple(v+2*a*z for v,a,z in zip(ell,d,c,strict=True))
    # The displacement z-T center satisfies the first-rectangle guard
    # y_1 >= .166, whose normal in diagonal coordinates is -Ti[1].
    residual=tuple(g+enclose(multiplier*v)for g,v in zip(grad,Ti[1],strict=True))
    dual=sum(g*g/a for g,a in zip(residual,d,strict=True)).sqrt()
    surcharge=multiplier*(center[1]-Q(".166"))
    upper=value+enclose(surcharge+radius**2)+enclose(radius)*dual
    reserve=Q(".00023")
    assert upper<enclose(Q("-.000259"))<-enclose(reserve)
    margin=verify_d900_piecewise_chord(Q(".0006994055"),reserve)

    # Only the ten head moments of this exact law are used.
    law=json.loads((ROOT/"three_cell_d900_central_template_hull_0920.json").read_text())["panel_averaged_law"]
    z=normalize_head(law)
    assert enclose(Q(".172"))<z[0]<enclose(Q(".201"))
    assert enclose(Q(".166"))<z[1]<enclose(Q(".196"))
    assert enclose(Q(".019"))<z[2]
    assert enclose(Q(".08"))<z[3]<enclose(Q(".23"))
    assert z[2]-enclose(Q(".65"))*z[3]<enclose(Q(".196"))
    diff=tuple(a-enclose(b)for a,b in zip(z,center,strict=True))
    shifted=tuple(sum(enclose(a)*b for a,b in zip(row,diff,strict=True))for row in T)
    distance=sum(enclose(a)*v*v for a,v in zip(weights,shifted,strict=True))
    assert distance<enclose(Q("1.29e-8"))<enclose(radius**2)

    print("ellipsoid radius",str(radius),"center upper",float(value.upper()),
          "whole ellipsoid gain upper",float(upper.upper()),"chord surplus",float(margin),
          "attained width-law distance squared",float(distance.upper()),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cached-price",action="store_true")
    args=parser.parse_args()
    source=Path(__file__).with_name("three_cell_d900_central_recentered_price_0920.json.xz")
    with lzma.open(source,"rt") as file:
        packet=json.load(file)
    verify(packet,full_price=not args.cached_price)


if __name__=="__main__":
    main()
