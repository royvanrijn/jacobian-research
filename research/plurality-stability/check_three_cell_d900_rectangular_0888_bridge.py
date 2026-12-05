"""Directed D900 residual price and continuous chord on an ordered moment rectangle."""
from fractions import Fraction as Q
import json
import lzma
from pathlib import Path

from flint import ctx
from check_three_cell_radial_angular_d875_seventh_outer import read, RECEIPT
from check_three_cell_radial_angular_price_secants import certify_price, SCALE
from check_three_cell_radial_residual_price import radial_completion
from check_three_cell_scaled_hermite_chord import (
    verify_curvature, verify_quadratic_cap, verify_scaled_chord,
)
from check_three_cell_sharp_angular_diagonal import WITNESSES

REF=Q(9,10)
LEFT=Q(221,250)
RIGHT=Q(111,125)
CAP=Q(111,100)
MARGIN=Q(46,10**6)
DATA=Path(__file__).with_name("three_cell_d900_rectangular_0888_bridge.json.xz")
VERTICES=tuple(tuple(map(Q,row)) for row in [
    (".025",".04"),(".035",".04"),(".035",".054"),(".027",".054"),(".025",".05"),
])

def main():
    ctx.prec=384
    with lzma.open(DATA,"rt") as source:
        d=json.load(source)
    assert Q(d["rate"])==RIGHT
    rec=read(RECEIPT)
    edges=tuple(map(Q,rec["edges"]))
    entries=json.loads(WITNESSES.read_text())["point_rank_one"]
    direction,=[tuple(x["direction"]) for x in entries if Q(x["rate"])==REF]
    schedule=tuple(tuple(map(Q,row)) for row in d["schedule"])
    template=tuple(tuple(map(Q,row)) for row in d["radial_test"])
    tau,tail=map(Q,(d["tau"],d["tail"]))
    price=d["price"]
    residual,pivot=radial_completion(RIGHT,REF,direction,schedule,edges,
                                     price,tau,tail,template)
    job=(RIGHT,RIGHT,edges,0,price,schedule,Q(1),True,True,(REF,direction),
         tuple(d["resolution"]))
    _,C=certify_price(job,radial_residual=residual)
    eta=tuple(Q(value,SCALE) for value in price["eta"])
    values=[]
    for x,y in VERTICES:
        beta=(x,y-x,-y)
        values.append(C+tau*sum(a*a for a in beta)+sum(a*b for a,b in zip(eta,beta,strict=True)))
    weakest=-max(values)
    assert weakest>MARGIN
    print("D900 right reserve",float(weakest),"directed radial pivot",float(pivot),flush=True)
    ctx.prec=100
    verify_quadratic_cap()
    verify_curvature(LEFT,RIGHT,CAP)
    print("strict squared-rate chord surplus",
          verify_scaled_chord(LEFT,RIGHT,Q(0),MARGIN,CAP),flush=True)

if __name__=="__main__":
    main()
