"""Directed balanced residual price closing the full old .920 far-corner triangle."""

import argparse
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

from flint import ctx

import check_three_cell_d900_corner_head_support as HEAD
from check_three_cell_d900_joint_moment_0920 import R, affine, complete, directions
from check_three_cell_d900_joint_moment_band import LEFT_MARGIN, R0, chord, left_endpoint
from check_three_cell_radial_angular_price_secants import certify_price
from check_three_cell_sharp_angular_diagonal import sharp_rows

INPUTS = Path(__file__).resolve().parent
SOURCES = Path(HEAD.__file__).resolve().parent
T = tuple((Q(x),Q(y)) for x,y in (
    (".27280625",".205665625"), (".28241875",".2123"), (".2761234375",".2123")))
CAP = Q(".21175")
X = Q("-.002136"), Q(".156596")
Y = Q(".164082"), Q(".311215")
CURVATURE = Q("7.5")


def clip_triangle():
    (x,y), B, C = T
    f = (CAP-y)/(B[1]-y)
    return (T[0], (x+f*(B[0]-x),CAP), (x+f*(C[0]-x),CAP))


def centered(x,y):
    return x,y-x,-y


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-left",action="store_true")
    parser.add_argument("--input",type=Path,default=INPUTS/"three_cell_d900_corner_complete_0920.json")
    parser.add_argument("--verified-output",type=Path,
                        help="Check a newly proposed packet and write its directed intercept.")
    parser.add_argument("--reserve",default=".006",help="Required right reserve for a new packet.")
    args = parser.parse_args()
    head = json.loads((SOURCES/"three_cell_d900_corner_head_support.json").read_text())
    HEAD.replay(head)
    caps={r["name"]:Q(r["directed"]) for r in head["rows"]}
    assert -caps["xmin"]>=X[0] and caps["xmax"]<=X[1]
    assert -caps["ymin"]>=Y[0] and caps["ymax"]<=Y[1]
    T0=clip_triangle()
    assert tuple(tuple(map(Q,u)) for u in head["T"])==T0
    data = json.loads(args.input.read_text())
    assert Q(data["rate"])==R and Q(data["c"])==Q(".8")
    price=data["price"]
    assert len(price["eta"])==2 and all(len(row)==3 for row in price["eta"])
    edges=tuple(map(Q,data["edges"]))
    assert edges[0]==1 and edges[-1]==0 and all(a>b for a,b in zip(edges,edges[1:]))
    g=tuple(tuple(map(Q,u))for u in data["template"])
    assert len(g)==len(edges)-1 and all(len(row)==3 and sum(row)==0 for row in g)
    assert g[-1]==(0,0,0)
    masses=[a-b for a,b in zip(edges,edges[1:])]
    assert all(sum(x*y for x,y in zip(masses,col,strict=True))==0
               for col in zip(*g,strict=True))
    theta=tuple(tuple(map(Q,u))for u in data["theta"])
    assert len(theta)==2 and len(theta[0])==len(theta[1])==2 and theta[0][1]==theta[1][0]
    assert theta[0][0]>0 and theta[0][0]*theta[1][1]>theta[0][1]**2
    coeff=directions()
    schedule=((Q(0),Q(data["c"])),)
    ctx.prec=780
    comp=complete(R,coeff,sharp_rows(R,True),price,theta,schedule,edges,g,Q(data["tail"]))
    _,U=certify_price((R,R,edges,0,price,schedule,Q(1),True,True,
                            (Q(1),coeff),tuple(data["resolution"])),radial_residual=comp)
    vertices=list(product([centered(*u) for u in T0],[centered(x,y) for x,y in product(X,Y)]))
    if args.verified_output:
        intercept=U
        right=Q(args.reserve)
    else:
        intercept=Q(data["directed_intercept"])
        assert U<=intercept
        right=Q(data["reserve"])
    exact=intercept+affine(vertices,price,theta)
    if not args.verified_output:
        assert exact==Q(data["directed_upper"])
    assert exact < -right
    print("full conditional head rectangle .920 upper",float(exact),flush=True)
    left_endpoint(SOURCES/"three_cell_d900_exterior_0892.json.xz",args.full_left)
    chord()
    E=CURVATURE*(R-R0)**2/2
    assert min(LEFT_MARGIN,right-E)>=LEFT_MARGIN
    print("full conditional head rectangle .892–.920 deficit >",float(LEFT_MARGIN),flush=True)
    if args.verified_output:
        data.update(directed_intercept=str(intercept),directed_upper=str(exact),reserve=str(right))
        args.verified_output.write_text(json.dumps(data,indent=2)+"\n")


if __name__=="__main__":
    main()
