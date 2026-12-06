"""Verify the recentered .920 pressure for two exact moment regions."""

import argparse
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

from flint import ctx

import check_three_cell_d900_corner_head_support as HEAD
from check_three_cell_d900_joint_moment_0920 import R, affine, complete, directions
from check_three_cell_d900_joint_moment_band import R0, chord
from check_three_cell_radial_angular_price_secants import certify_price
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_sharp_angular_diagonal import sharp_rows

ROOT=Path(__file__).resolve().parent
REGIONS={
    "ray": ((".208",".229",".106",".125"),("-5/9","1"),"-.230",".035"),
    "balanced": ((".172",".201",".166",".196"),("-1",".65"),"-.196",".017"),
}

def centered(vs):
    return [(x,y-x,-y) for x,y in vs]

def run(case,path):
    d=json.loads(path.read_text())
    assert d["case"]==case and Q(d["rate"])==R and Q(d["c"])==Q(".8")
    price=d["price"]
    assert len(price["eta"])==2 and all(len(row)==3 for row in price["eta"])
    edges=tuple(map(Q,d["edges"]))
    assert edges[0]==1 and edges[-1]==0 and all(a>b for a,b in zip(edges,edges[1:]))
    theta=tuple(tuple(map(Q,u))for u in d["theta"])
    assert len(theta)==2 and len(theta[0])==len(theta[1])==2 and theta[0][1]==theta[1][0]
    assert theta[0][0]>0 and theta[0][0]*theta[1][1]>theta[0][1]**2
    schedule=((Q(0),Q(d["c"])),)
    g=tuple(tuple(map(Q,u))for u in d["template"])
    assert len(g)==len(edges)-1 and all(len(row)==3 and sum(row)==0 for row in g)
    assert g[-1]==(0,0,0)
    masses=[a-b for a,b in zip(edges,edges[1:])]
    assert all(sum(x*y for x,y in zip(masses,col,strict=True))==0
               for col in zip(*g,strict=True))
    coeff=directions()
    ctx.prec=780
    comp=complete(R,coeff,sharp_rows(R,True),price,theta,schedule,edges,g,Q(d["tail"]))
    _,U=certify_price((R,R,edges,0,price,schedule,Q(1),True,True,
                            (Q(1),coeff),tuple(d["resolution"])),radial_residual=comp)
    intercept=Q(d["directed_intercept"])
    assert U<=intercept
    source_box,normals,cap,res=REGIONS[case]
    xa,xb,ya,yb=map(Q,source_box)
    T=((xa,ya),(xb,ya),(xb,yb),(xa,yb))
    assert T==tuple(tuple(map(Q,u))for u in d["head"]["first"])
    # Useless outside the actual support cuts, but contains every feasible moment
    # already by Cauchy-Schwarz, the strict probe norm below and |p-b|²<=2/3.
    assert sum(a*a for a in coeff[1])<1
    W=tuple((Q(x),Q(y)) for x,y in ((-1,-1),(1,-1),(1,1),(-1,1)))
    ctx.prec=300
    for rec in d["head"]["support"]:
        v,eta,xi=[tuple(map(Q,rec[k]))for k in ("v","eta","xi")]
        value=Q(rec["value"])
        UB,n=HEAD.bound(v,eta,xi,T)
        assert UB<enclose(value),(rec["name"],UB,value)
        W=HEAD.clip(W,v,value)
    assert W==tuple(tuple(map(Q,v))for v in d["head"]["second"])
    normal=tuple(map(Q,normals))
    assert normal==tuple(map(Q,d["normal"])) and Q(cap)==Q(d["cap"])
    domain=HEAD.clip(W,normal,Q(cap))
    assert domain
    val=intercept+affine(list(product(centered(T),centered(domain))),price,theta)
    assert val==Q(d["directed_upper"]) and val < -Q(res)==-Q(d["reserve"])
    # The canonical .892 exterior theorem applies by |beta1| >= |x1|.
    assert xa>Q(".0259")
    debit=Q("7.5")*(R-R0)**2/2
    assert debit==Q(".00294") < Q(res)
    print(case,"directed .920 upper",float(val),"cap",cap,
          "whole band deficit > v *",float(Q(res)-debit),"for interpolation fraction v>0",flush=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("case",nargs="?",choices=tuple(REGIONS))
    ap.add_argument("--input",type=Path)
    a=ap.parse_args()
    chord()
    for case in (a.case,) if a.case else REGIONS:
        run(case,a.input or ROOT/f"three_cell_d900_recenter_0920_{case}.json")
