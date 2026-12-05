"""Replay three broad radial-residual D875 price regions at .8825."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import combinations
import json,lzma
from pathlib import Path

from check_three_cell_radial_angular_price_secants import certify_price,SCALE
from check_three_cell_radial_residual_price import radial_completion
import check_three_cell_radial_angular_d875_seventh_outer as exterior

def polygon(bounds):
    xl,xh,yl,yh=map(Q,bounds.split(","))
    rows=[(Q(1),Q(0),xh),(-Q(1),Q(0),-xl),(Q(0),Q(1),yh),(Q(0),-Q(1),-yl),
          (Q(1),-Q(2),Q(0)),(-Q(2),Q(1),Q(0))]
    ans=[]
    for (a,b,c),(e,f,g) in combinations(rows,2):
        denom=a*f-b*e
        if not denom:
            continue
        x=(f*c-b*g)/denom
        y=(a*g-c*e)/denom
        if all(a*x+b*y<=c for a,b,c in rows):
            ans.append((x,y))
    return sorted(set(ans))



def verify(record):
    source=exterior.read(exterior.RECEIPT)
    edges=tuple(map(Q,source["edges"]))
    rate,ref=Q(record["rate"]),Q(source["probe_rate"])
    assert rate==Q(".8825") and ref==Q(".875")
    direction=tuple(source["direction"])
    schedule=tuple(tuple(map(Q,u)) for u in record["schedule"])
    tau,tail=map(Q,(record["tau"],record["tail"]))
    template=tuple(tuple(map(Q,r)) for r in record["radial_test"])
    adjustment,pivot=radial_completion(rate,ref,direction,schedule,edges,record["price"],tau,tail,template)
    job=(rate,rate,edges,0,record["price"],schedule,Q(1),True,True,(ref,direction),tuple(record["resolution"]))
    _,C=certify_price(job,radial_residual=adjustment)
    eta=tuple(Q(x,SCALE) for x in record["price"]["eta"])
    values=[]
    for a,b in polygon(record["box"]):
        z=(a,b-a,-b)
        values.append(C+tau*sum(u*u for u in z)+sum(v*u for v,u in zip(eta,z,strict=True)))
    bound=max(values)
    assert bound<-Q(record["reserve"]),(record["tag"],bound)
    print(record["tag"],"radial pivot",float(pivot),"upper",float(bound),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    with lzma.open(Path(__file__).with_name("three_cell_radial_residual_pilots.json.xz"),"rt") as source:
        records=json.load(source)
    if args.workers==1:
        list(map(verify,records))
    else:
        with ProcessPoolExecutor(args.workers) as pool:
            list(pool.map(verify,records))


if __name__=="__main__":
    main()
