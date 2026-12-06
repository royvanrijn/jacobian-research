"""Directed north negative-ray comparison at .920."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, product
from fractions import Fraction as Q
from pathlib import Path

from flint import arb, ctx

from check_three_cell_d900_adaptive_price_cover_0920 import (
    RECEIPT as BASE, SOURCE, add_angular_norms, matrix, radial_data, read, upper_price,
)
from check_three_cell_d900_corner_head_support import bound, clip
from check_three_cell_d900_joint_moment_0920 import directions
from check_three_cell_scaled_hermite_chord import enclose, verify_no_left_uniform_margin
from check_three_cell_d900_adaptive_pilot_price_0920 import SCHUR_PENALTY

RECEIPT = Path(__file__).with_name("three_cell_d900_north_negative_0920.json.xz")
FIRST = tuple(tuple(map(Q, xy)) for xy in ((".201",".125"), (".233",".125"), (".233",".166"), (".201",".166")))
RIGHT = Q(".0071297")
STEP = Q(".012")

def projected_polygon(data):
    assert [list(map(str, xy)) for xy in FIRST] == data["first"]
    assert sum(c*c for c in directions()[1]) < Q(9,2)
    poly = ((Q(-1),Q(-1)),(Q(0),Q(-1)),(Q(0),Q(1)),(Q(-1),Q(1)))
    for v, cap, eta, xi in data["support"]:
        v,eta,xi = (tuple(map(Q, row)) for row in (v,eta,xi))
        limit = Q(cap)
        hi,_ = bound(v,eta,xi,FIRST)
        assert hi < enclose(limit)
        poly = clip(poly,v,limit)
    assert poly
    return poly


def cells(data,poly):
    step=Q(data["step"])
    assert step==STEP
    lower,upper=zip(*((min(q),max(q))for q in zip(*poly)))
    chosen={(x,y):(row,order) for x,y,row,order in data["cells"]}
    assert len(chosen)==len(data["cells"])
    for x,y in product(*(range((a/step).__floor__(),(b/step).__ceil__())for a,b in zip(lower,upper,strict=True))):
        target=poly
        for direction,cap in (((-1,0),-x*step),((1,0),(x+1)*step),
                              ((0,-1),-y*step),((0,1),(y+1)*step)):
            if target:
                target=clip(target,direction,cap)
        if target:
            row,order=chosen.pop((x,y))
            assert sorted(order)==[0,1,2]
            yield target,tuple((i,Q(p,16))for i,p in row),order
    assert not chosen

def prove(data, packets):
    ctx.prec=500
    poly=projected_polygon(data)
    ds=list(cells(data,poly))
    pairs=set()
    for _,row,_ in ds:
        choices=tuple(i for i,_ in row)
        assert tuple(sorted(set(choices)))==choices and sum(w for _,w in row)==1
        assert all(0<=i<len(packets) and w>0 for i,w in row)
        pairs|=set(combinations(choices,2))
    prices,norms,ends=radial_data(packets,read(SOURCE),sorted(pairs))
    add_angular_norms(packets,norms,ends)
    theta=matrix(SCHUR_PENALTY)
    worst=-arb(1)
    for region,row,order in ds:
        C=sum(enclose(w)*prices[i][0]for i,w in row)
        l=sum((enclose(w)*prices[i][1]for i,w in row),matrix(((0,0,0),(0,0,0))))
        C-=sum(enclose(w*v)*norms[i,j]for (i,w),(j,v) in combinations(row,2))
        for (x,y),(u,v) in product(FIRST,region):
            head=matrix(((x,y-x,-y),(u,v-u,-v)))
            th=theta*head
            U=C+sum(head[j,k]*(th[j,k]+l[j,order[k]])for j,k in product(range(2),range(3)))
            assert U<enclose(-RIGHT),(region,U)
            worst=max(worst,U.upper())
    debt=verify_no_left_uniform_margin(Q(".892"), Q(".920"), RIGHT)
    print("exhaustive negative ray",len(ds),"cells; upper at .920",worst.str(14),
          "no-left chord debit",debt.str(14),flush=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs",type=int,default=3)
    parser.add_argument("--full-prices",action="store_true",help="also replay the inherited adaptive prices")
    parser.add_argument("--geometry-only",action="store_true",help="use already replayed continuum intercepts")
    args=parser.parse_args()
    data=read(RECEIPT)
    source=read(SOURCE)
    previous={packet["name"]:packet for packet in read(BASE)["prices"]}
    packets=[{**source,**(previous[item] if isinstance(item,str) else item)}for item in data["prices"]]
    chosen=[packet for item,packet in zip(data["prices"],packets,strict=True)
             if args.full_prices or not isinstance(item,str)]
    assert chosen
    if not args.geometry_only:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            list(pool.map(upper_price,chosen))
    prove(data,packets)

if __name__=="__main__":
    main()
