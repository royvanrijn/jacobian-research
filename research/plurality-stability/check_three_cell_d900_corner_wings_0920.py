"""Directed support, cached angular prices, and full same-profile wing joins."""
import argparse,json
from itertools import product
from fractions import Fraction as Q
from pathlib import Path

from flint import arb,ctx
from check_three_cell_d900_joint_moment_0920 import affine,DATA,complete,directions
from check_three_cell_radial_angular_price_band import SCALE
from check_three_cell_radial_angular_price_secants import certify_price
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_sharp_angular_diagonal import sharp_rows

S=Path(__file__).resolve().parent
import check_three_cell_d900_corner_head_support as HEAD
X=(Q("-.002136"),Q(".156596"))
Y=(Q(".16"),Q(".196"))
TOP=Q(".311215")
R=Q(".92")


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def quad(B,theta):
    def lp(a,b):
        x,y=a
        u,v=b
        return 2*x*u+2*y*v-x*v-y*u
    W=(B[:2],B[2:])
    return sum(ta*lp(W[i],W[j])for i,row in enumerate(theta)for j,ta in enumerate(row))


def tangent(price,theta,T,W):
    U=[a+b for a in T for b in W]
    P=tuple((min(x)+max(x))/2 for x in zip(*U,strict=True))
    E=max(quad(tuple(x-y for x,y in zip(q,P,strict=True)),theta)for q in U)
    slope=tuple(Q(i,SCALE)for a,b,c in price["eta"]for i in [a-b,b-c])
    step=[]
    for i in range(4):
        plus=tuple(z+int(j==i)for j,z in enumerate(P))
        minus=tuple(z-int(j==i)for j,z in enumerate(P))
        step.append((quad(plus,theta)-quad(minus,theta))/2)
    return tuple(x+y for x,y in zip(slope,step,strict=True)),E-quad(P,theta)


def support(ell,eta,xi,T,W):
    diff=tuple(x-y for x,y in zip(ell,eta,strict=True))
    row=[(diff[0],diff[2]),(Q(0),Q(0)),(-diff[1],-diff[3])]
    polys=[]
    tail=arb(0)
    for (a,b),c in zip(row,xi,strict=True):
        pp,nm=HEAD.tvalue((a,b))
        poly=list(pp)
        poly[0]-=c
        polys.append(poly)
        tail=max(tail,(2*enclose(nm)*(-arb(20)).exp()+abs(enclose(c))*(-arb(40)).exp()).upper())
    S,near=HEAD.integral_upper(polys)
    constant=max(dot(eta[:2],v)for v in T)+max(dot(eta[2:],v)for v in W)+sum(xi)/3
    return (enclose(constant)+S+tail).upper(),near


def join(B):
    # The canonical far-corner band proof uses raw packet 13 at .892
    # for the entire old first-moment triangle and curvature 7.5.
    A,E=Q(".00278"),Q(".00294")
    return A-(A+E-B)**2/(4*E)


def justify(theta):
    assert len(theta)==2 and len(theta[0])==len(theta[1])==2
    assert theta[0][1]==theta[1][0] and theta[0][0]>0
    assert theta[0][0]*theta[1][1]>theta[0][1]**2


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cached-angular",action="store_true",
                        help="Use the already verified lower-wing angular intercept.")
    parser.add_argument("--support",type=Path,default=S/"three_cell_d900_corner_head_support.json")
    parser.add_argument("--low-price",type=Path,default=S/"three_cell_d900_corner_wing_low_price.json")
    parser.add_argument("--low-cover",type=Path,default=S/"three_cell_d900_corner_wing_low_cover.json")
    args=parser.parse_args()
    d=json.loads(args.support.read_text())
    HEAD.replay(d)
    caps={r["name"]:Q(r["directed"])for r in d["rows"]}
    assert -caps["xmin"]>=X[0] and caps["xmax"]<=X[1]
    assert -caps["ymin"]>=Y[0] and caps["ymax"]<=TOP
    T0=tuple(tuple(map(Q,u))for u in d["T"])
    V=tuple((x,y-x,-y)for x,y in T0)

    high=json.loads(DATA.read_text())
    theta=tuple(tuple(map(Q,u))for u in high["theta"])
    justify(theta)
    W=tuple((x,y-x,-y)for x,y in
             ((X[0],Q(".276")),(X[0],TOP),(X[1],Q(".300")),(X[1],TOP)))
    upper=Q(high["directed_intercept"])+affine(list(product(V,W)),high["price"],theta)
    assert upper<-Q(".00016")
    assert join(Q(".00016"))>Q(".00015")
    print("high wing right upper",float(upper),"band deficit",float(join(Q(".00016"))),flush=True)

    low=json.loads(args.low_price.read_text())
    assert Q(low["rate"])==R and Q(low["c"])==Q(".8")
    theta=tuple(tuple(map(Q,u))for u in low["theta"])
    justify(theta)
    if not args.cached_angular:
        edges=tuple(map(Q,low["edges"]))
        g=tuple(tuple(map(Q,row))for row in low["template"])
        mass=[a-b for a,b in zip(edges,edges[1:])]
        assert all(dot(mass,col)==0 for col in zip(*g,strict=True))
        coeff=directions()
        schedule=((Q(0),Q(low["c"])),)
        ctx.prec=780
        comp=complete(R,coeff,sharp_rows(R,True),low["price"],theta,schedule,edges,g,Q(low["tail"]))
        _,intercept=certify_price((R,R,edges,0,low["price"],schedule,Q(1),True,True,
            (Q(1),coeff),tuple(low["resolution"])),radial_residual=comp)
        assert intercept<=Q(low["intercept"])
    ctx.prec=300
    exp=json.loads(args.low_cover.read_text())
    assert tuple(map(Q,exp["x"]))==X and tuple(map(Q,exp["y"]))==Y
    nx,ny=exp["nx"],exp["ny"]
    xx=[X[0]+(X[1]-X[0])*Q(j,nx)for j in range(nx+1)]
    yy=[Y[0]+(Y[1]-Y[0])*Q(j,ny)for j in range(ny+1)]
    seen=set()
    worst=Q(-1)
    for rec in exp["cells"]:
        i,j=rec["i"],rec["j"]
        assert (i,j) not in seen and 0<=i<nx and 0<=j<ny
        seen.add((i,j))
        xb,yb=(xx[i],xx[i+1]),(yy[j],yy[j+1])
        assert tuple(map(Q,rec["xb"]))==xb and tuple(map(Q,rec["yb"]))==yb
        W=tuple(product(xb,yb))
        ell,C=tangent(low["price"],theta,T0,W)
        assert C==Q(rec["taylor"])
        U,near=support(ell,tuple(map(Q,rec["eta"])),tuple(map(Q,rec["xi"])),T0,W)
        assert U<enclose(Q(rec["support"]))
        value=Q(rec["support"])+C+Q(low["intercept"])
        assert value==Q(rec["upper"]) and value<-Q(".001"),(i,j,value)
        worst=max(worst,value)
    assert seen==set(product(range(nx),range(ny)))
    assert join(Q(".001"))>Q(".00088")
    print("low wing right upper",float(worst),"band deficit",float(join(Q(".001"))),
         "complete subcells",len(seen),flush=True)


if __name__=="__main__":
    main()
