"""Directed comparison on the fifth D875 slab, [.870,.875]."""

import argparse
from fractions import Fraction as Q
import json
import lzma
from pathlib import Path

from flint import arb, ctx
import check_three_cell_radial_angular_price_inner as inner
from check_three_cell_radial_angular_d875_fourth import angular_curvature, tilted_row, verify_radial
from check_three_cell_radial_angular_probe_transition import verify_chord, verify_endpoint
from check_three_cell_sharp_angular_diagonal import sharp_rows, WITNESSES
from check_three_cell_radial_angular_prices import enclose


REFERENCE=Q(".875")
LOW=Q(".870")
MID=Q(".8725")
HIGH=Q(".875")
DEGREE=48
SMALL=Q(".008")
UPPER=Q(".025")
UPPER_AT_RIGHT=Q(".016")


RECEIPT = Path(__file__).with_name("three_cell_radial_angular_d875_fifth.json.xz")


def check_curvature(direction):
    tau=Q(".6107")
    verify_radial(list(tilted_row(LOW)),HIGH,direction,tau,Q(".999962"),Q(1))
    tail=arb(2)/3*enclose(Q(18)).gamma_upper(arb(3)/2)
    weight=enclose(tau/Q(".06"))+tail/enclose(SMALL**2)
    angular=max(angular_curvature(Q(j,10000),Q(j+1,10000)) for j in range(8700,8750))
    assert angular<enclose(Q("471.445"))
    assert angular*weight<4800
    charge=enclose(Q(4800)*(MID-LOW)**2/2)
    assert MID-LOW==HIGH-MID
    return charge


def verify_inner(records,direction):
    ctx.prec=384
    check_curvature(direction)
    inner.configure_width_grid(360,Q(1,25))
    K=Q(4800)
    EARLY=Q(".8718")
    settings = {
        "band":(LOW,HIGH,Q(".8591"),Q(".6272"),Q(".85905")),
        "mid":(MID,MID,Q(".848"),Q(".62"),Q(".8477")),
        "early":(EARLY,EARLY,Q(".8468"),Q(".62"),Q(".8465")),
        "right":(HIGH,HIGH,Q(".8509"),Q(".6186"),Q(".8506")),
    }
    verified=set()

    def load(i,tag):
        a,b,c,tau,finite=settings[tag]
        row=sharp_rows(a,fine=True)
        if tag not in verified:
            verify_radial(row,b,direction,tau,finite,c)
            verified.add(tag)
        inner.load_case(a,b,dict(records[i],c=str(c),tau=str(tau)),
                        probe=(direction,REFERENCE),radial_row=row,signed_remainder=True)

    def verify_annuli(cases,rho,start,end):
        previous=start
        for index,tag,lower,upper,price_scale,density,reserve in cases:
            a,b,k,margin=map(Q,(lower,upper,price_scale,reserve))
            assert a<=previous<b
            previous=b
            load(index,tag)
            p=enclose(rho)
            value=inner.run_test(p,p,enclose(k*b),density,enclose(k*a))
            kk=enclose(k)
            bound=inner.TAU-kk*inner.GAMMA+kk*kk*(value+inner.GAMMA-inner.TAU)
            assert bound < -enclose(margin),(a,b,bound)
            print("inner",rho,a,b,bound.upper(),flush=True)
        assert previous==end

    for j in range(1740,1750):
        load("V" if j<1746 else "U","band")
        a,b=map(enclose,(Q(j,2000),Q(j+1,2000)))
        assert inner.run_test(a,b,enclose(SMALL),360)<-enclose(Q(".006"))

    verify_annuli([
        ("n","right",".008",".013","1",330,".009"),
        ("n","right",".012",".016","1",330,".009"),
    ],HIGH,SMALL,UPPER_AT_RIGHT)
    verify_annuli([
        ("A","mid",".008",".0093","1",430,".010"),
        ("A","mid",".0092",".013","1",430,".010"),
        ("B","mid",".012",".016","1",430,".010"),
        ("C","mid",".0155",".019","1",430,".010"),
        ("D","mid",".0185",".0214","1",430,".010"),
    ],MID,SMALL,Q(".0214"))
    verify_annuli([
        ("D","early",".0208",".022","1",500,".006"),
        ("D","early",".0219",".023",".97",500,".006"),
    ],EARLY,Q(".0208"),Q(".023"))

    def check_chord(l,u,left,right):
        left,right=map(enclose,(left,right))
        assert (left.sqrt()+right.sqrt())**2>enclose(K*(u-l)**2/2)
    check_chord(LOW,MID,Q(".001"),Q(".010"))
    check_chord(MID,HIGH,Q(".010"),Q(".009"))
    check_chord(LOW,EARLY,Q(".001"),Q(".006"))
    check_chord(EARLY,HIGH,Q(".006"),Q(".0000141")/Q(".023")**2)
    check_chord(LOW,HIGH,Q(".0000059")/UPPER**2,Q(".0000141")/UPPER**2)



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    with lzma.open(RECEIPT, "rt") as source:
        data = json.load(source)
    point, = [rec for rec in json.loads(WITNESSES.read_text())["point_rank_one"]
              if Q(rec["rate"]) == REFERENCE]
    direction = tuple(point["direction"])
    caps = tuple(map(Q,point["caps"]))
    assert len(direction) == DEGREE
    assert tuple(data["direction"]) == direction and tuple(map(Q,data["caps"])) == caps
    edges = tuple(map(Q,data["edges"]))
    assert edges[0] == 1 and edges[-1] == 0
    assert all(lo > hi for lo,hi in zip(edges,edges[1:]))
    ctx.prec = 384
    verify_endpoint(data,(HIGH,"875",UPPER_AT_RIGHT,Q(".0000141")),edges,args.workers,
                    (REFERENCE,direction,caps))
    verify_chord(LOW,HIGH,Q("3.74"),Q(".0000125"),Q(".0000141"))
    verify_inner(data["phase"],direction)

if __name__=="__main__":
    main()
