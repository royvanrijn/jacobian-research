"""Directed north positive-ray comparison at .920."""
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
from check_three_cell_scaled_hermite_chord import enclose, simplex_terms, QUADRATIC_CAP, verify_quadratic_cap
from check_three_cell_d900_exterior_0892 import RIGHT as L,INPUT,ancestor
from check_three_cell_d900_adaptive_pilot_price_0920 import SCHUR_PENALTY

RECEIPT = Path(__file__).with_name("three_cell_d900_north_positive_0920.json.xz")
FIRST = tuple(tuple(map(Q, xy)) for xy in ((".208", ".125"), (".229", ".125"),
                                           (".229", ".14"), (".208", ".14")))
STEP = Q(".008")

def projected_polygon(data):
    assert [list(map(str, xy)) for xy in FIRST] == data["first"]
    assert sum(c*c for c in directions()[1]) < Q(9,2)
    poly = ((Q(0),Q(-1)),(Q(1),Q(-1)),(Q(1),Q(1)),(Q(0),Q(1)))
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

a,b=Q(".892"),Q(".920")
def per_corner_debits(lefts, panels=64):
    verify_quadratic_cap()
    ctx.prec=300
    q=QUADRATIC_CAP
    def terms(rate):
        x=enclose(rate)
        ret,sl,_=simplex_terms(x)
        return ret/x-enclose(q)*x, (x*sl-ret-enclose(q)*x*x)/(2*x**3)
    qa,_=terms(a)
    qb,_=terms(b)
    rows=[]
    for j in range(panels):
        lo=a+(b-a)*j/panels;hi=a+(b-a)*(j+1)/panels
        x=(lo+hi)/2
        qx,qxp=terms(x)
        for radius in (lo,hi):
            v=(radius**2-a*a)/(b*b-a*a)
            tangent=qx+qxp*enclose(radius**2-x*x)
            cost=qa*enclose(1-v)+qb*enclose(v)-tangent
            rows.append((v,cost))
    out=[]
    for upper in lefts:
        assert upper<0
        debt=arb(0)
        for v,cost in rows:
            diff=cost+enclose((1-v)*upper/a)
            if v==0:
                assert diff<0
            else:
                debt=max(debt,(enclose(b/v)*diff).upper())
        scale=10**11
        rounded=Q(int((debt*scale).upper().ceil().unique_fmpz())+1,scale)
        out.append(rounded)
    return tuple(out)


def first_debits(data, geometry_only):
    coefficients = tuple(Q(z,2**24)*Q(".9")**j for j,z in enumerate(ancestor.DIRECTION,1))
    assert directions()[0][:len(coefficients)] == coefficients
    assert not any(directions()[0][len(coefficients):])
    old=ancestor.load(INPUT)
    selected=(11,15)
    recipe=old["recipes"][108]
    assert recipe==["mix",15,11,"1/2"]
    cost=tuple(map(Q,data["costs"]))
    assert len(cost)==2
    if not geometry_only:
        with ProcessPoolExecutor(2) as pool:
            checked=tuple(pool.map(ancestor.evaluate,((L,old["raw"][i])for i in selected)))
        assert all(u<=v for u,v in zip(checked,cost,strict=True))
    vals=[Q(0)]*len(old["raw"])
    for i,c in zip(selected,cost,strict=True):
        vals[i]=c
    ctx.prec=220
    ((c,t,eta),)=ancestor.old_full.make_price_bank(L,old["raw"],vals,[recipe])
    assert t>=0
    lefts=tuple(c+t*ancestor.energy(x)+sum(u*v for u,v in zip(eta,ancestor.label(x),strict=True))for x in FIRST)
    return per_corner_debits(lefts)

def prove(data, packets, geometry_only):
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
    debts=first_debits(data,geometry_only)
    print("first-corner chord charges", [float(x)for x in debts],flush=True)
    for region,row,order in ds:
        C=sum(enclose(w)*prices[i][0]for i,w in row)
        l=sum((enclose(w)*prices[i][1]for i,w in row),matrix(((0,0,0),(0,0,0))))
        C-=sum(enclose(w*v)*norms[i,j]for (i,w),(j,v) in combinations(row,2))
        for ((x,y),Debt),(u,v) in product(zip(FIRST,debts,strict=True),region):
            head=matrix(((x,y-x,-y),(u,v-u,-v)))
            th=theta*head
            U=C+sum(head[j,k]*(th[j,k]+l[j,order[k]])for j,k in product(range(2),range(3)))
            assert U+enclose(Debt)<0,(region,U,Debt)
            worst=max(worst,(U+enclose(Debt)).upper())
    print("exhaustive positive ray",len(ds),"cells; upper at .920 after paired chord charge",worst.str(14),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs",type=int,default=3)
    parser.add_argument("--full-prices",action="store_true",help="also replay the inherited adaptive prices")
    parser.add_argument("--geometry-only",action="store_true",help="use already replayed continuum intercepts")
    args=parser.parse_args()
    data=read(RECEIPT)
    source=read(SOURCE)
    previous={packet["name"]:packet for packet in read(BASE)["prices"]}
    negative=RECEIPT.with_name("three_cell_d900_north_negative_0920.json.xz")
    previous.update({packet["name"]:packet for packet in read(negative)["prices"] if isinstance(packet,dict)})
    packets=[{**source,**(previous[item] if isinstance(item,str) else item)}for item in data["prices"]]
    chosen=[packet for item,packet in zip(data["prices"],packets,strict=True)
             if args.full_prices or not isinstance(item,str)]
    assert chosen
    if not args.geometry_only:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            list(pool.map(upper_price,chosen))
    prove(data,packets,args.geometry_only)

if __name__=="__main__":
    main()
