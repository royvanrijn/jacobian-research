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


def distance_squared(head,center,T,weights):
    diff=tuple(a-enclose(b)for a,b in zip(head,center,strict=True))
    shifted=tuple(sum(enclose(a)*b for a,b in zip(row,diff,strict=True))for row in T)
    return sum(enclose(a)*v*v for a,v in zip(weights,shifted,strict=True))


def verify_central_membership(head):
    assert enclose(Q(".172"))<head[0]<enclose(Q(".201"))
    assert enclose(Q(".166"))<head[1]<enclose(Q(".196"))
    assert enclose(Q(".019"))<head[2]
    assert enclose(Q(".08"))<head[3]<enclose(Q(".23"))
    assert head[2]-enclose(Q(".65"))*head[3]<enclose(Q(".196"))


def ellipsoid_upper(p, center, radius, multiplier):
    assert Q(p["rate"])==R and Q(p["alpha"])==1-R**2
    assert p["diagonal_order"]==p["resolution"][3]==186
    assert radius>0 and multiplier>=0
    assert len(center)==10
    west=json.loads((ROOT/"three_cell_d900_two_phase_west_price_0920.json").read_text())
    source=json.loads((ROOT/"three_cell_d900_two_phase_west_head_0920.json").read_text())
    assert p["theta"]==west["theta"] and p["alpha"]==west["alpha"]
    T,weights,_,_,_=verify_quadratic(source,west)
    Ti=inverse(T)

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

    return upper, T, Ti, weights, d, c, value, residual, dual, surcharge


def verify(packet,full_price=True):
    p=packet["price"]
    center=parse(packet["center"])
    radius=Q(packet["radius"])
    multiplier=Q(packet["normal_multiplier"])
    assert radius in (Q(".0108"),Q(".058"))
    if full_price:
        replay_price(p)
    upper,T,Ti,weights,d,c,value,residual,dual,surcharge=ellipsoid_upper(p,center,radius,multiplier)
    reserve=Q(".00023")
    upper_goal=Q("-.000259") if radius==Q(".0108") else Q("-.00030")
    assert upper<enclose(upper_goal)<-enclose(reserve)
    margin=verify_d900_piecewise_chord(Q(".0006994055"),reserve)

    # Only the ten head moments of this exact law are used.
    law=json.loads((ROOT/"three_cell_d900_central_template_hull_0920.json").read_text())["panel_averaged_law"]
    z=normalize_head(law)
    verify_central_membership(z)
    distance=distance_squared(z,center,T,weights)
    assert distance<enclose(Q("1.29e-8"))<enclose(radius**2)

    print("ellipsoid radius",str(radius),"center upper",float(value.upper()),
          "whole ellipsoid gain upper",float(upper.upper()),"chord surplus",float(margin),
          "attained width-law distance squared",float(distance.upper()),flush=True)
    if radius==Q(".058"):
        with lzma.open(ROOT/"three_cell_d900_central_shared_caps_0920.json.xz","rt") as file:
            second=normalize_head(json.load(file)["laws"][1])
        half=tuple((a+b)/2 for a,b in zip(z,second,strict=True))
        verify_central_membership(half)
        enlarged=distance_squared(half,center,T,weights)
        assert enclose(Q(".0567")**2)<enlarged<enclose(Q(".0569")**2)
        assert enclose(Q(".0108")**2)<enlarged<enclose(radius**2)
        print("attained enlargement radius",float(enlarged.sqrt().lower()),
              float(enlarged.sqrt().upper()),"head",
              [float(v.mid()) for v in half[:4]],flush=True)


        shifted_radius=Q(".1409")
        shifted_center=tuple(z-g/(2*a)for z,g,a in zip(c,residual,d,strict=True))
        shifted_center_value=value+enclose(surcharge)-dual*dual/4
        shifted_upper=shifted_center_value+enclose(shifted_radius**2)
        assert shifted_upper<enclose(Q("-.00028"))<-enclose(reserve)
        assert dual/2<enclose(Q(".082826"))
        assert radius+Q(".082826")<shifted_radius

        mixed=tuple((a+3*b)/4 for a,b in zip(z,second,strict=True))
        verify_central_membership(mixed)
        distance=distance_squared(mixed,center,T,weights)
        assert enclose(Q(".085")**2)<distance<enclose(Q(".086")**2)
        assert distance>enclose(radius**2)
        fitted=tuple(sum(enclose(a)*v for a,v in zip(row,mixed,strict=True))for row in T)
        shifted_distance=sum(a*(u-v)*(u-v)for a,u,v in zip(d,fitted,shifted_center,strict=True))
        assert enclose(Q(".1365")**2)<shifted_distance<enclose(Q(".1368")**2)
        assert shifted_distance<enclose(shifted_radius**2)
        physical_center=tuple(sum(enclose(a)*v for a,v in zip(row,shifted_center,strict=True))for row in Ti)
        print("shifted ellipsoid radius",str(shifted_radius),"center physical head",
              [float(v.mid()) for v in physical_center[:4]],"center upper",
              float(shifted_center_value.upper()),"whole ellipsoid gain upper",
              float(shifted_upper.upper()),"original center displacement upper",
              float((dual/2).upper()),flush=True)
        print("attained shifted enlargement distances",float(distance.sqrt().upper()),
              float(shifted_distance.sqrt().upper()),"head",
              [float(v.mid()) for v in mixed[:4]],flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cached-price",action="store_true")
    args=parser.parse_args()
    source=Path(__file__).with_name("three_cell_d900_central_recentered_price_0920.json.xz")
    with lzma.open(source,"rt") as file:
        packet=json.load(file)
    original=packet["original"]
    refined=packet["refined"]
    assert parse(original["center"])==parse(refined["center"])
    assert Q(original["radius"])==Q(".0108") and Q(refined["radius"])==Q(".058")
    verify(original,full_price=not args.cached_price)
    verify(refined,full_price=not args.cached_price)


if __name__=="__main__":
    main()
