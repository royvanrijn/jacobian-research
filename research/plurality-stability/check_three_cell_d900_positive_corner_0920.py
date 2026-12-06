"""Verify the positive low-ray phase boxes at the upper-left first-head corner."""
import argparse
import json
import lzma
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

from flint import ctx

from check_three_cell_d900_angular_rank_one_0920 import angular_row_mass, price_intercept
from check_three_cell_d900_joint_moment_0920 import R, affine
from check_three_cell_d900_rank_ray_0920 import ROOT,template_centers
from check_three_cell_angular_radial_rank_cap import ROWS,verify_rank_cap
from check_three_cell_radial_angular_price_band import SCALE
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord
from three_cell_radial_angular_rank_probe import make_rank_probe


def phases(packet):
    entries=json.loads((ROOT/"three_cell_angular_radial_rank_one.json").read_text())
    with ctx.workprec(900):
        for row in entries:
            if Q(row["rate"])==R:
                verify_rank_cap(row)
    edges=tuple(map(Q,packet["edges"]))
    coefficients=[]
    for m in (1,2):
        mass=angular_row_mass(R,186,m)
        probe=make_rank_probe(R,186,m,mass,edges)
        coefficients.extend((probe.alpha,)*3)
    ratios=tuple(Q(ROWS[R,m][0][2])for m in (1,2)for _ in range(3))
    assert ratios==tuple(map(Q,(".804",".804",".804",".799",".799",".799")))
    centers=template_centers(packet)
    phase=tuple(Q(q,SCALE)for line in packet["phase_price"]for q in line)
    refined=tuple(enclose(s)+2*enclose(1-b)*x for s,b,x in zip(phase[6:],ratios,centers,strict=True))
    constant=-sum(enclose(1-b)*x*x for b,x in zip(ratios,centers,strict=True))
    return (*coefficients,*ratios),(*map(enclose,phase[:6]),*refined),constant


def check_box(packet,radii=None):
    ctx.prec=500
    assert Q(packet["rate"])==R and packet["resolution"][3]==186
    entries=tuple(tuple(map(Q,u))for u in packet["head_box"])
    assert len(entries)==16 and all(a<b for a,b in entries)
    assert entries[:2]==((Q(".208"),Q(".209")),(Q(".124"),Q(".125")))
    if radii is not None:
        x,z,c=radii
        half=(x,x)+(z,)*6+(c,)*6
        center=tuple(map(Q,packet["head_center"]))
        assert len(center)==16
        entries=entries[:2]+tuple((v-d,v+d)for v,d in zip(center[2:],half,strict=True))
    assert entries[2][0]>=0 and entries[3][1]<=Q(".14")
    assert Q(5,9)*entries[2][1]-entries[3][0]<=Q(".230")
    assert entries[0][0]>Q(".0259")
    theta=tuple(tuple(map(Q,u))for u in packet["theta"])
    assert theta[0][1]==theta[1][0] and theta[0][0]>0
    assert theta[0][0]*theta[1][1]>theta[0][1]**2
    P=[tuple((x,y-x,-y)for x,y in product(*entries[k:k+2]))for k in (0,2)]
    radial=affine(product(*P),packet["price"],theta)
    diag,linear,const=phases(packet)
    angular=const
    for q,g,line in zip(diag,linear,entries[4:],strict=True):
        assert q>0
        angular+=max((enclose(q*x*x)+g*enclose(x)).upper()for x in line)
    intercept=Q(packet["intercept"])
    upper=(enclose(intercept+radial)+angular).upper()
    return upper,entries


def ellipsoid(packet,radius2):
    ctx.prec=500
    assert radius2>0 and Q(packet["rate"])==R and packet["resolution"][3]==186
    first=tuple(tuple(map(Q,u))for u in packet["head_box"][:2])
    assert first==((Q(".208"),Q(".209")),(Q(".124"),Q(".125")))
    assert first[0][0]>Q(".0259")
    center=tuple(map(Q,packet["head_center"]))
    assert len(center)==16
    x,y=center[2:4]
    beta=(x,y-x,-y)
    theta=tuple(tuple(map(Q,u))for u in packet["theta"])
    assert theta[0][1]==theta[1][0] and theta[0][0]>0
    assert theta[0][0]*theta[1][1]>theta[0][1]**2
    eta=tuple(Q(q,SCALE)for q in packet["price"]["eta"][1])
    diagonal,linear,const=phases(packet)
    gradient=tuple(g+2*enclose(a*c)for a,g,c in zip(diagonal,linear,center[4:],strict=True))
    phase_base=const+sum(enclose(a*c*c)+g*enclose(c)
                         for a,g,c in zip(diagonal,linear,center[4:],strict=True))
    ang_metric=sum(g*g/enclose(a)for a,g in zip(diagonal,gradient,strict=True))
    largest=None
    for u,v in product(*first):
        other=(u,v-u,-v)
        a,b=tuple(eta[i]-eta[i+1]+2*theta[0][1]*(other[i]-other[i+1])
                  +2*theta[1][1]*(beta[i]-beta[i+1])for i in range(2))
        rad_metric=(a*a+b*b+(a+b)**2)/(3*theta[1][1])
        radial=affine(((other,beta),),packet["price"],theta)
        base=phase_base+enclose(Q(packet["intercept"])+radial)
        # Cauchy--Schwarz in the positive quadratic on the last 14 axes.
        value=(base+enclose(radius2)+(enclose(radius2)*(ang_metric+enclose(rad_metric))).sqrt()).upper()
        largest=value if largest is None else max(largest,value)
    return largest


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    source=Path(__file__).resolve().parent
    parser.add_argument("--price",nargs="+",type=Path,default=[source/"three_cell_d900_positive_corner_prices_0920.json.xz"])
    parser.add_argument("--radii",nargs=3)
    parser.add_argument("--ellipsoid")
    parser.add_argument("--reserve",default=".000500")
    parser.add_argument("--full-price",action="store_true")
    args=parser.parse_args()
    packets=[]
    for f in args.price:
        if f.suffix==".xz":
            with lzma.open(f,"rt") as source_file:
                raw=json.load(source_file)
        else:
            raw=json.loads(f.read_text())
        packets.extend(raw if isinstance(raw,list) else [raw])
    replayed=set()
    price_fields=("rate","c","theta","tail","edges","template",
                  "price","phase_price","intercept","resolution")
    for packet in packets:
        if args.full_price:
            key=json.dumps([packet[k]for k in price_fields],separators=(",",":"))
            if key not in replayed:
                price_intercept(packet,tuple(packet["resolution"]))
                replayed.add(key)
        box=tuple(map(Q,args.radii)) if args.radii is not None else None
        if args.ellipsoid or "ellipsoid" in packet:
            radius=Q(args.ellipsoid or packet["ellipsoid"])
            upper=ellipsoid(packet,radius)
        else:
            upper,_=check_box(packet,box)
            radius=packet.get("box_radii") if box is None else list(map(str,box))
        if "comparison_cap" in packet and not (args.ellipsoid or args.radii):
            assert upper<enclose(Q(packet["comparison_cap"]))
        print("positive corner radii",radius,"right gain upper",float(upper),flush=True)
        reserve=Q(args.reserve)
        assert upper<enclose(-reserve)
        surplus=verify_d900_piecewise_chord(Q(".0003919"),reserve)
        print("same-profile scaled chord, strict surplus",float(surplus),flush=True)

if __name__=="__main__":
    main()
