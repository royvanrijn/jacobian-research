"""Verify the second .920 ellipsoid in the central D900 rectangle."""
import argparse
from fractions import Fraction as Q
import json
import lzma
from pathlib import Path
from flint import ctx
from check_three_cell_d900_angular_rank_one_0920 import ROOT,angular_row_mass
from check_three_cell_d900_angular_variance_0920 import replay_price
from check_three_cell_d900_central_template_hull_0920 import normalize_head
from check_three_cell_d900_positive_ray_high_0920 import inverse
from check_three_cell_d900_two_phase_west_head_0920 import parse,verify_quadratic
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord
R=Q(".92")
D=2**24
CAPS=(Q(".201"),Q("-.172"),Q(".196"),Q("-.166"))
RESERVE=Q(".00023")

def center_upper(p,h0,lams,T,Ti,d):
    assert Q(p["rate"])==R and Q(p["alpha"])==1-R**2
    assert p["diagonal_order"]==p["resolution"][3]==186
    M=tuple(angular_row_mass(R,186,m)for m in (1,2))
    assert all(enclose(Q(p["alpha"]))*mass<=v for j,mass in enumerate(M)for v in d[4+3*j:7+3*j])
    h=tuple(enclose(Q(a-b,D))for row in p["price"]["eta"]for a,b in zip(row[:-1],row[1:],strict=True))
    h+=tuple(enclose(Q(a,D))*mass for mass,pr in zip(M,p["phase_price"],strict=True)for a in pr)
    ell=tuple(sum(h[i]*enclose(Ti[i][j])for i in range(10))for j in range(10))
    c=tuple(enclose(sum(a*b for a,b in zip(row,h0,strict=True)))for row in T)
    value=enclose(Q(p["intercept"]))+sum(v*z+a*z*z for v,a,z in zip(ell,d,c,strict=True))
    grad=tuple(v+2*a*z for v,a,z in zip(ell,d,c,strict=True))
    A=(h0[0],-h0[0],h0[1],-h0[1])
    assert min(lams)>=0 and len(lams)==4
    us=tuple(a-b for a,b in zip(CAPS,A,strict=True))
    lA=tuple((lams[0]-lams[1])*a+(lams[2]-lams[3])*b for a,b in zip(Ti[0],Ti[1],strict=True))
    residual=tuple(g-enclose(a)for g,a in zip(grad,lA,strict=True))
    center=tuple(v-g/(2*a)for v,g,a in zip(c,residual,d,strict=True))
    offset=sum(a*b for a,b in zip(lams,us,strict=True))
    dual=sum(g*g/a for g,a in zip(residual,d,strict=True))
    minimum=value+enclose(offset)-dual/4
    return minimum,center,dual

def verify(packet,full_price=True):
    p=packet["price"]
    west=json.loads((ROOT/"three_cell_d900_two_phase_west_price_0920.json").read_text())
    source=json.loads((ROOT/"three_cell_d900_two_phase_west_head_0920.json").read_text())
    assert p["theta"]==west["theta"] and p["alpha"]==west["alpha"]
    if full_price:
        replay_price(p)
    T,weights,_,_,_=verify_quadratic(source,west)
    Ti=inverse(T)
    ctx.prec=350
    d=tuple(map(enclose,weights))
    minimum,c,dual=center_upper(p,parse(packet["center"]),parse(packet["box_multipliers"]),T,Ti,d)
    assert minimum<-enclose(RESERVE)
    R0=(-minimum-enclose(RESERVE)).sqrt()
    rr=Q(packet["shifted_radius"])
    assert rr==Q(".068")
    assert minimum+enclose(rr**2)<enclose(Q("-.00034549"))<-enclose(RESERVE)
    old_path=ROOT/"three_cell_d900_central_recentered_price_0920.json.xz"
    with lzma.open(old_path,"rt") as source:
        old=json.load(source)["refined"]
    lam=Q(old["normal_multiplier"])
    _,orig,_=center_upper(old["price"],parse(old["center"]),(Q(0),Q(0),Q(0),lam),T,Ti,d)
    new=normalize_head(packet["law"])
    with lzma.open(ROOT/"three_cell_d900_central_shared_caps_0920.json.xz","rt") as source:
        shoulder=normalize_head(json.load(source)["laws"][1])
    h=tuple((1023*a+b)/1024 for a,b in zip(new,shoulder,strict=True))
    assert enclose(Q(".172"))<h[0]<enclose(Q(".201"))
    assert enclose(Q(".166"))<h[1]<enclose(Q(".196"))
    assert enclose(Q(".019"))<h[2] and enclose(Q(".080"))<h[3]<enclose(Q(".23"))
    # The largest stretched neighborhood uses stretch 486. Its first
    # sine coordinate upper also bounds all smaller centered stretches.
    variance=json.loads((ROOT/"three_cell_d900_angular_variance_0920.json").read_text())
    reference=next(x for x in variance if x["name"]=="width-law-neighborhood")
    a,b=map(Q,reference["phase_bounds"][0])
    widest=(a+b)/2+486*(b-a)/2
    assert min(h[4:7])>enclose(widest)
    rank=json.loads((ROOT/"three_cell_d900_angular_rank_one_0920.json").read_text())
    assert h[2]<enclose(Q(rank["center"][2])-Q(rank["radius"]))
    z=tuple(sum(enclose(a)*v for a,v in zip(row,h,strict=True))for row in T)
    distance=lambda star:sum(a*(v-x)*(v-x)for a,v,x in zip(d,z,star,strict=True)).sqrt()
    d_old,d_new=distance(orig),distance(c)
    assert d_old>enclose(Q(".1670492"))>enclose(Q(".1409"))
    assert d_new<enclose(Q(".00016575"))<enclose(rr)
    margin=verify_d900_piecewise_chord(Q(".0006994055"),RESERVE)
    assert margin>0
    print("new shifted radius",str(rr),"center upper",float(minimum.upper()),
          "gain upper",float((minimum+enclose(rr**2)).upper()),
          "maximal allowed radius",float(R0.lower()),"chord reserve",float(margin),flush=True)
    print("attained width-law head",[float(v.mid()) for v in h],
          "old distance lower",float(d_old.lower()),"new distance upper",float(d_new.upper()),flush=True)
    center_separation=sum(a*(u-v)*(u-v)for a,u,v in zip(d,orig,c,strict=True)).sqrt()
    assert center_separation<enclose(Q(".1409")+rr)
    law_upper=json.loads((ROOT/"three_cell_d900_central_template_hull_0920.json").read_text())["panel_averaged_law"]
    old_law=normalize_head(law_upper)
    common=tuple((a+b)/2 for a,b in zip(old_law,h,strict=True))
    assert enclose(Q(".172"))<common[0]<enclose(Q(".201"))
    assert enclose(Q(".166"))<common[1]<enclose(Q(".196"))
    common_z=tuple(sum(enclose(a)*v for a,v in zip(row,common,strict=True))for row in T)
    common_distance=lambda star:sum(a*(v-x)*(v-x)for a,v,x in zip(d,common_z,star,strict=True)).sqrt()
    overlap=(common_distance(orig),common_distance(c))
    assert overlap[0]<enclose(Q(".1409")) and overlap[1]<enclose(rr),overlap
    print("attained overlap distances",[float(v.upper()) for v in overlap],flush=True)
    print("physical part of shifted center",[float(sum(enclose(a)*v for a,v in zip(row,c,strict=True)).mid())
          for row in Ti[:4]],"raw center distance",float((dual.sqrt()/2).upper()),
          "center separation upper",float(center_separation.upper()),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cached-price",action="store_true")
    args=parser.parse_args()
    source=Path(__file__).with_name("three_cell_d900_central_middle_west_0920.json.xz")
    with lzma.open(source,"rt") as file:
        packet=json.load(file)
    verify(packet,full_price=not args.cached_price)


if __name__=="__main__":
    main()
