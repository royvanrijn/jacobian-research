"""Directed selected-price exterior comparison at correlation 883/1000."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
import lzma
import subprocess
import sys
from pathlib import Path

from flint import ctx

import check_three_cell_radial_angular_d875_seventh_outer as exterior
from check_three_cell_radial_angular_price_band import energy,subdivide
from check_three_cell_radial_angular_price_secants import certify_price,SCALE
from check_three_cell_radial_angular_probe_transition import probe_vector,verify_annular_gram
from check_three_cell_sharp_angular_diagonal import WITNESSES
from check_three_cell_radial_residual_price import radial_completion
from check_three_cell_d875_exterior_08825 import RATE as LEFT
from check_three_cell_scaled_hermite_chord import (
    verify_curvature, verify_quadratic_cap, verify_scaled_chord,
)


RATE=Q(883,1000)
# The left inner annulus reserve is (.002)*(.0235^2)>1.1e-6.
LEFT_RESERVE=Q(11,10**7)
REF=Q(7,8)
RADIUS=Q(47,2000)
RESERVE=Q(42,10**8)
INPUT=Path(__file__).with_name("three_cell_d875_exterior_0883.json.xz")


def evaluate(args):
    record,edges,direction=args
    ctx.prec=384
    tau,tail=map(Q,(record["tau"],record["tail"]))
    assert 0<tau<1
    schedule=tuple(tuple(map(Q,u)) for u in record["schedule"])
    assert schedule[0][0]==0 and all(0<tail<c<1 for _,c in schedule)
    assert all(a<b for (a,_),(b,_) in zip(schedule,schedule[1:]))
    if "radial_test" in record:
        template=tuple(tuple(map(Q,row)) for row in record["radial_test"])
        adjustment,_=radial_completion(RATE,REF,direction,schedule,edges,
                                        record["price"],tau,tail,template)
    else:
        adjustment=None
        vector=probe_vector(direction,len(direction),RATE,REF)
        verify_annular_gram(RATE,len(direction),vector,tau,schedule,tail,True)
    job=(RATE,RATE,edges,0,record["price"],schedule,Q(1),True,True,
         (REF,direction),tuple(record["resolution"]))
    _,C=certify_price(job,radial_residual=adjustment)
    return C


def verify_cover(data,constants,caps):
    assert Q(data["inner_radius"])==RADIUS and Q(data["reserve"])==RESERVE
    local=set(data["local"])
    accepted=dict(data["accepted"])
    assert len(local)==len(data["local"])==36
    assert len(accepted)==len(data["accepted"])==239
    assert len(data["prices"])==len(constants)==38
    assert set(accepted.values())==set(range(len(constants)))
    assert not local&accepted.keys()
    leaves=local|accepted.keys()
    prefixes={path[:j] for path in leaves for j in range(1,len(path))}
    assert not leaves&prefixes
    seen=set()
    worst=Q(-1)
    prices=[
        (C,Q(record["tau"]),tuple(sorted(Q(x,SCALE) for x in record["price"]["eta"])))
        for record,C in zip(data["prices"],constants,strict=True)
    ]
    def visit(path,T):
        nonlocal worst
        if path in prefixes:
            for i,subtriangle in enumerate(subdivide(T)):
                visit(path+str(i),subtriangle)
            return
        assert path in leaves and path not in seen
        seen.add(path)
        if path in local:
            assert max(map(energy,T))<=RADIUS*RADIUS
            return
        C,tau,w=prices[accepted[path]]
        upper=C+max(tau*energy(v)+sum(x*y for x,y in zip(w,exterior.label(v),strict=True)) for v in T)
        assert upper<-RESERVE,(path,upper)
        worst=max(worst,upper)
    U,L=caps
    assert U/2<L and L/2<U
    zero=(Q(0),Q(0))
    visit("0",(zero,(U,U/2),(U,L)))
    visit("1",(zero,(U,L),(L/2,L)))
    assert seen==leaves
    print("exterior",RATE,"priced",len(accepted),"inner",len(local),
          "selected prices",len(prices),"strict reserve",float(-worst),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--full", action="store_true", help="also replay the inner comparison and join")
    args=parser.parse_args()
    with lzma.open(INPUT,"rt") as source:
        data=json.load(source)
    assert Q(data["rate"])==RATE
    old=exterior.read(exterior.RECEIPT)
    edges=tuple(map(Q,old["edges"]))
    assert edges[0]==1 and edges[-1]==0 and all(a>b for a,b in zip(edges,edges[1:]))
    point,=[entry for entry in json.loads(WITNESSES.read_text())["point_rank_one"]
            if Q(entry["rate"])==REF]
    direction=tuple(point["direction"])
    caps=tuple(map(Q,point["caps"]))
    assert tuple(old["direction"])==direction and len(direction)==48
    assert tuple(map(Q,old["caps"]))==caps
    jobs=[(record,edges,direction) for record in data["prices"]]
    if args.workers==1:
        constants=list(map(evaluate,jobs))
    else:
        with ProcessPoolExecutor(args.workers) as pool:
            constants=list(pool.map(evaluate,jobs))
    verify_cover(data,constants,caps)
    ctx.prec = 100
    verify_quadratic_cap()
    cap = Q("1.04")
    verify_curvature(LEFT, RATE, cap)
    print("strict exterior join surplus",
          verify_scaled_chord(LEFT, RATE, LEFT_RESERVE, RESERVE, cap), flush=True)

    if args.full:
        inner = INPUT.with_name("check_three_cell_d875_inner_0883.py")
        subprocess.run([sys.executable, "-B", str(inner), "--workers", str(args.workers)], check=True)
        print("unrestricted strict comparison through", RATE, flush=True)


if __name__=="__main__":
    main()
