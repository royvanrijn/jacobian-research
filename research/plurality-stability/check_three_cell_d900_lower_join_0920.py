"""Replay the closed lower D900 first-head rectangles through .920."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path

from flint import arb, ctx

from check_three_cell_d900_east_link_0920 import (
    PERMUTATIONS, VALUE_ERROR, first_subdivision, inherited_prices, left_bank,
    rectangle, second_subdivision,
)
from check_three_cell_d900_adaptive_price_cover_0920 import (
    RECEIPT as BASE, SCHUR_PENALTY, SOURCE, add_angular_norms, matrix, radial_data, read, upper_price,
)
from check_three_cell_d900_corner_head_support import clip, physical
from check_three_cell_d900_exterior_0892 import ancestor
from check_three_cell_d900_north_atlas_0920 import conditional_support
from check_three_cell_d900_north_positive_0920 import per_corner_debits
from check_three_cell_radial_angular_prices import enclose

RECEIPT = Path(__file__).with_name("three_cell_d900_lower_join_0920.json.xz")
EXPECTED = {
    "low": ((".181", ".208"), (".080", ".125")),
    "cap": ((".181", ".185"), (".125", ".140")),
}


def ordered_corners(rect):
    (a,b),(c,d)=rect
    vertices=((a,c),(b,c),(b,d),(a,d))
    return clip(clip(vertices,(1,-2),Q(0)),(-2,1),Q(0))


def conditional_polygon(vertices, cuts):
    outer=((Q(-1),Q(-1)),(Q(1),Q(-1)),(Q(1),Q(1)),(Q(-1),Q(1)))
    for raw_v,raw_eta,raw_xi,raw_cap in cuts:
        v,eta,xi=tuple(tuple(map(Q,row)) for row in (raw_v,raw_eta,raw_xi))
        cap=Q(raw_cap)
        upper=conditional_support(((Q(0),Q(0)),),v,eta,xi)
        assert upper < enclose(cap)
        shift=max(sum(u*a for u,a in zip(eta,corner,strict=True)) for corner in vertices)
        outer=clip(outer,v,cap+shift)
    assert outer
    return outer


def oriented_packet(packet, permutation):
    """Apply the same label permutation to every field of a continuum price."""
    def orient(row):
        return [row[i] for i in permutation]
    tests=packet["price"]
    return {**packet,
            "price": {**tests, "balance": orient(tests["balance"]),
                      "eta": [orient(row) for row in tests["eta"]],
                      "probes": [[orient(row) for row in block] for block in tests["probes"]]},
            "radial_template": [orient(row) for row in packet["radial_template"]]}


def charged_vertices(vertices, bank, member):
    c,t,eta=bank[member]
    assert t>=0
    values=tuple(c+t*ancestor.energy(x)+sum(u*v for u,v in zip(eta,ancestor.label(x),strict=True))
                 for x in vertices)
    charges=per_corner_debits(tuple(v+VALUE_ERROR for v in values))
    return tuple(zip(vertices,charges,strict=True))


def refine_first(rectangles, split):
    """Refine a listed first rectangle by a rational horizontal cut."""
    cuts = {}
    for item in split:
        index, ratio = (item, Q(1,2)) if type(item) is int else (item[0], Q(item[1]))
        assert 0<=index<len(rectangles) and 0<ratio<1 and index not in cuts
        cuts[index]=ratio
    rows=[]
    for i,(x,y) in enumerate(rectangles):
        if i not in cuts:
            rows.append((x,y))
        else:
            c,d=y
            mid=c+cuts[i]*(d-c)
            rows.extend(((x,(c,mid)),(x,(mid,d))))
    return tuple(rows)


def cover(data, packet_basis, source, geometry_only, jobs, expected=EXPECTED):
    ctx.prec=500
    assert sum(c*c for c in physical()[1]) < Q(9,2)
    left=left_bank(data,geometry_only,jobs)
    assert all(0 <= index < len(packet_basis) and 0 <= orientation < len(PERMUTATIONS)
               for index, orientation in data["orientations"])
    packets=[oriented_packet(packet_basis[index],PERMUTATIONS[orientation])
             for index,orientation in data["orientations"]]
    pairs=set()
    for rec in data["regions"]:
        for row in rec["witnesses"]:
            ids=tuple(i for i,_ in row)
            assert tuple(sorted(set(ids)))==ids and sum(w for _,w in row) in (16,256)
            assert all(0<=i<len(packets) and w>0 for i,w in row)
            pairs |= set(combinations(ids,2))
    prices,norms,ends=radial_data(packets,source,sorted(pairs))
    add_angular_norms(packets,norms,ends)
    theta=matrix(SCHUR_PENALTY)
    assert len(data["regions"]) == len(expected)
    assert {rec["name"] for rec in data["regions"]} == set(expected)
    for rec in data["regions"]:
        name=rec["name"]
        rect=rectangle(rec["first"])
        assert rect==rectangle(expected[name])
        first=refine_first(first_subdivision(rect,*rec["counts"]),rec["refine_y"])
        declared=tuple(rectangle(p["first"])for p in rec["pieces"])
        assert first==declared
        step=Q(rec["step"])
        assert step>0 and rect[0][0]>Q(".0259")
        worst=-arb(1)
        n_closed=0
        it=iter(rec["witnesses"])
        for j, p in enumerate(rec["pieces"]):
            vertices=ordered_corners(declared[j])
            if not vertices:
                assert not p["cuts"]
                continue
            poly=conditional_polygon(vertices,p["cuts"])
            charges=charged_vertices(vertices,left,data["anchors"][f"{name}-{j}"])
            for part in second_subdivision(poly,step):
                row=next(it)
                denominator=sum(w for _,w in row)
                weights=tuple((i,Q(w,denominator))for i,w in row)
                C=sum(enclose(w)*prices[i][0]for i,w in weights)
                C-=sum(enclose(w*v)*norms[i,j]for (i,w),(j,v) in combinations(weights,2))
                eta=sum((enclose(w)*prices[i][1]for i,w in weights),matrix(((0,0,0),(0,0,0))))
                for ((x,y),charge),(u,v) in product(charges,part):
                    beta=matrix(((x,y-x,-y),(u,v-u,-v)))
                    th=theta*beta
                    upper=C+sum(beta[j,k]*(th[j,k]+eta[j,k]) for j,k in product(range(2),range(3)))
                    U=upper+enclose(charge+VALUE_ERROR)
                    assert U<0,(name,n_closed,vertices,(u,v),row,float(U))
                    worst=max(worst,U.upper())
                n_closed+=1
        assert next(it,None) is None and n_closed==rec["count"]
        print(name, rect, "closed",n_closed,"worst charged",worst.str(14),flush=True)


def main(expected=EXPECTED, receipt=RECEIPT, extra_receipts=()):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt",type=Path,nargs="?",default=receipt)
    parser.add_argument("--jobs",type=int,default=5)
    parser.add_argument("--full-prices",action="store_true")
    parser.add_argument("--geometry-only",action="store_true")
    args=parser.parse_args()
    data=read(args.receipt)
    source=read(SOURCE)
    previous=inherited_prices(tuple(BASE.with_name(f"three_cell_d900_{tag}_0920.json.xz")
                                    for tag in ("east_link","intermediate_bridge"))+tuple(extra_receipts))
    packets=[{**source,**(previous[item] if isinstance(item,str) else item)}
             for item in data["prices"]]
    if not args.geometry_only:
        fresh=[packet for item,packet in zip(data["prices"],packets,strict=True)
               if args.full_prices or not isinstance(item,str)]
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            list(pool.map(upper_price,fresh))
    cover(data,packets,source,args.geometry_only,args.jobs,expected)

if __name__=="__main__":
    main()
