"""Replay direct two-probe value comparisons on the remaining D900 rectangles."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from pathlib import Path

from flint import arb, ctx

from check_three_cell_d900_adaptive_price_cover_0920 import (
    RECEIPT, R, SCHUR_PENALTY, SOURCE, add_angular_norms, matrix, radial_data, read, upper_price,
)
from check_three_cell_d900_corner_head_support import clip, physical
from check_three_cell_d900_exterior_0892 import RIGHT as L, INPUT as LEFT_INPUT, ancestor
from check_three_cell_d900_north_positive_0920 import per_corner_debits
from check_three_cell_d900_north_atlas_0920 import conditional_support
from check_three_cell_radial_angular_prices import enclose

ATLAS_NAMES = ("north_negative", "north_positive", "north_atlas", "northeast", "northwest")
PERMUTATIONS = tuple(permutations(range(3)))
VALUE_ERROR = Q(1, 10**6)
REGIONS = {
    "en": ((".230", ".273"), (".153", ".196"), 4637),
    "e": ((".229", ".260"), (".116", ".153"), 5895),
}


def rectangle(raw):
    a,b=tuple(tuple(map(Q,row)) for row in raw)
    assert a[0]<a[1] and b[0]<b[1]
    return a,b


def first_subdivision(first, x_count, y_count):
    intervals=[]
    for (a,b), count in zip(first,(x_count,y_count),strict=True):
        assert type(count) is int and count>0
        points=[a+(b-a)*i/count for i in range(count+1)]
        intervals.append(tuple(zip(points,points[1:])))
    return tuple(product(*intervals))


def polygon(first, cuts):
    assert sum(c*c for c in physical()[1]) < Q(9,2)
    assert first[0][0] > Q(".0259")
    outer=((Q(-1),Q(-1)),(Q(1),Q(-1)),(Q(1),Q(1)),(Q(-1),Q(1)))
    corners=tuple(product(*first))
    for raw_v,raw_eta,raw_xi,raw_cap in cuts:
        v,eta,xi=tuple(tuple(map(Q,row)) for row in (raw_v,raw_eta,raw_xi))
        cap=Q(raw_cap)
        upper=conditional_support(((Q(0),Q(0)),),v,eta,xi)
        assert upper < enclose(cap)
        shift=max(sum(u*a for u,a in zip(eta,corner,strict=True)) for corner in corners)
        outer=clip(outer,v,cap+shift)
    assert outer
    return outer


def second_subdivision(poly, step):
    intervals=[]
    for j in range(2):
        a,b=min(v[j] for v in poly),max(v[j] for v in poly)
        assert a<b
        points=(a,*(k*step for k in range(a//step+1,b//step+1) if k*step<b),b)
        intervals.append(tuple(zip(points,points[1:])))
    for (e,f),(g,h) in product(*intervals):
        v=poly
        for n,b in (((-1,0),-e),((1,0),f),((0,-1),-g),((0,1),h)):
            if v:
                v=clip(v,n,b)
        if v:
            yield v


def inherited_prices(extra_receipts=()):
    base={}
    files=(RECEIPT, *(RECEIPT.with_name(f"three_cell_d900_{tag}_0920.json.xz") for tag in ATLAS_NAMES),
           *extra_receipts)
    for path in files:
        for row in read(path)["prices"]:
            if isinstance(row,str):
                continue
            assert row["name"] not in base or base[row["name"]]==row
            base[row["name"]]=row
    return base


def left_bank(data, geometry_only, jobs):
    chosen=set(data["anchors"].values())
    assert all(type(index) is int and index>=0 for index in chosen)
    ids=tuple(sorted(map(int,data["left_costs"])))
    rhs=tuple(Q(data["left_costs"][str(i)]) for i in ids)
    old=ancestor.load(LEFT_INPUT)
    coefficients=tuple(Q(z,2**24)*Q(".9")**j for j,z in enumerate(ancestor.DIRECTION,1))
    assert physical()[0][:len(coefficients)]==coefficients
    assert not any(physical()[0][len(coefficients):])
    inputs=[]
    for i in sorted(chosen):
        recipe=old["recipes"][i]
        need=(recipe[1],recipe[2]) if recipe[0] in ("mix", "mix_tau", "mix_tau_perm") else (recipe[1],)
        assert set(need)<=set(ids)
        inputs.append(recipe)
    if not geometry_only and ids:
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            checked=tuple(pool.map(ancestor.evaluate,((L,old["raw"][i]) for i in ids)))
        assert all(l<=r for l,r in zip(checked,rhs,strict=True))
    values=[Q(0)]*len(old["raw"])
    for i,v in zip(ids,rhs,strict=True):
        values[i]=v
    return dict(zip(sorted(chosen),ancestor.old_full.make_price_bank(L,old["raw"],values,inputs),strict=True))


def left_charges(first, bank, member):
    c,t,eta=bank[member]
    assert t>=0
    values=tuple(c+t*ancestor.energy(x)+sum(u*v for u,v in zip(eta,ancestor.label(x),strict=True))
                 for x in product(*first))
    return per_corner_debits(tuple(v+VALUE_ERROR for v in values))


def cover(data, packets, geometry_only, jobs, expected_regions=REGIONS):
    ctx.prec=500
    left=left_bank(data,geometry_only,jobs)
    pairs=set()
    for rec in data["regions"]:
        for row,_ in rec["witnesses"]:
            if row:
                ids=tuple(i for i,_ in row)
                assert tuple(sorted(set(ids)))==ids and sum(w for _,w in row)==16
                assert all(0<=i<len(packets) and w>0 for i,w in row)
                pairs |= set(combinations(ids,2))
    prices,norms,ends=radial_data(packets,read(SOURCE),sorted(pairs))
    add_angular_norms(packets,norms,ends)
    theta=matrix(SCHUR_PENALTY)
    assert len(data["regions"]) == len(expected_regions)
    assert {rec["name"] for rec in data["regions"]} == set(expected_regions)
    for rec in data["regions"]:
        name=rec["name"]
        rect=rectangle(rec["first"])
        wanted_x,wanted_y,count=expected_regions[name]
        assert rect==rectangle((wanted_x,wanted_y))
        whole=first_subdivision(rect,*rec["counts"])
        declared=tuple(rectangle(p["first"])for p in rec["pieces"])
        assert whole==declared
        step=Q(rec["step"])
        assert step>0
        worst=-arb(1)
        n_closed=0
        it=iter(rec["witnesses"])
        for j, p in enumerate(rec["pieces"]):
            first=declared[j]
            poly=polygon(first,p["cuts"])
            charges=left_charges(first,left,data["anchors"][f"{name}-{j}"])
            for part in second_subdivision(poly,step):
                row,payload=next(it)
                assert row
                perm=PERMUTATIONS[payload]
                weights=tuple((i,Q(w,16))for i,w in row)
                C=sum(enclose(w)*prices[i][0]for i,w in weights)
                C-=sum(enclose(w*v)*norms[i,j]for (i,w),(j,v) in combinations(weights,2))
                eta=sum((enclose(w)*prices[i][1]for i,w in weights),matrix(((0,0,0),(0,0,0))))
                for ((x,y),charge),(u,v) in product(zip(product(*first),charges,strict=True),part):
                    beta=matrix(((x,y-x,-y),(u,v-u,-v)))
                    th=theta*beta
                    upper=C+sum(beta[j,k]*(th[j,k]+eta[j,perm[k]]) for j,k in product(range(2),range(3)))
                    U=upper+enclose(charge+VALUE_ERROR)
                    assert U<0,(name,first,(u,v),row,float(U))
                    worst=max(worst,U.upper())
                n_closed+=1
        assert next(it,None) is None and n_closed==count
        print(name, rect, "closed",n_closed,"worst charged",worst.str(14),flush=True)


def main(expected_regions=REGIONS, default_receipt=None, extra_receipts=()):
    if default_receipt is None:
        default_receipt=Path(__file__).with_name("three_cell_d900_east_link_0920.json.xz")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt",type=Path,nargs="?",
                        default=default_receipt)
    parser.add_argument("--jobs",type=int,default=5)
    parser.add_argument("--full-prices",action="store_true")
    parser.add_argument("--geometry-only",action="store_true")
    args=parser.parse_args()
    data=read(args.receipt)
    source=read(SOURCE)
    previous=inherited_prices(extra_receipts)
    packets=[{**source,**(previous[item] if isinstance(item,str) else item)}
             for item in data["prices"]]
    if not args.geometry_only:
        fresh=[packet for item,packet in zip(data["prices"],packets,strict=True)
               if args.full_prices or not isinstance(item,str)]
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            list(pool.map(upper_price,fresh))
    cover(data,packets,args.geometry_only,args.jobs,expected_regions)

if __name__=="__main__":
    main()
