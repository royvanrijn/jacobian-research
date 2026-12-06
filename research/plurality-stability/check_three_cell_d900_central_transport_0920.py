"""Verify transported .920 central head trees and the full signed annulus cap."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path
from time import perf_counter

from flint import ctx
import check_three_cell_d900_corner_head_support as HEAD
from check_three_cell_d900_two_phase_west_head_0920 import (
    JointSupport,parse,replay_query,verify_geometry,verify_quadratic,
)
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import (
    verify_curvature,verify_d900_piecewise_chord,verify_quadratic_cap,verify_scaled_chord,
)
from check_three_cell_d900_joint_moment_0920 import directions
from check_three_cell_radial_residual_price import laguerre_values


from check_three_cell_d900_angular_rank_one_0920 import ROOT as F
D=2**34
LEFT=Q(".0006994055")
RIGHT=Q(".00023")

def up(x):
    y=Q(int((x.upper()*2**42).ceil().unique_fmpz())+1,2**42)
    assert x<enclose(y)
    return y


def shift(multipliers,i):
    return sum(Q(w,D)for j,w in multipliers if j==i)


def tree(state,rootlo,roothi):
    nodes={0:(rootlo,roothi)}
    identifiers={0}
    for parent,left,right,i,point in state["cut_history"]:
        lo,hi=nodes.pop(parent)
        boundary=Q(point)
        assert lo[i]<boundary<hi[i]
        ls,us=list(lo),list(hi)
        ls[i]=us[i]=boundary
        assert left!=right and left not in identifiers and right not in identifiers
        identifiers.update((left,right))
        nodes[left]=lo,tuple(us)
        nodes[right]=tuple(ls),hi
    assert set(nodes)=={p["id"]for p in state["frontier"]}
    assert len(nodes)==len(state["frontier"])
    return nodes


def cost(T,d,l,u,ell):
    return (tuple(v+sum(d0*(x+y)*a[j]for d0,x,y,a in zip(d,l,u,T,strict=True))
                  for j,v in enumerate(ell)),
            -sum(d0*x*y for d0,x,y in zip(d,l,u,strict=True)))


def bound_shift(a,L,U,l,u,weights,delta,move):
    penalty=sum(weights[k]*(U[k]-u[k])+weights[k+len(a)]*(l[k]-L[k])for k in range(len(a)))
    delta_secant=0
    for d,lo,hi,x,y in zip(a,L,U,l,u,strict=True):
        t=lo+hi-x-y
        delta_secant+=d*(max(t*lo,t*hi)+x*y-lo*hi)
    return move*delta+penalty+delta_secant


def valid_base(state,base,k,delta):
    n,c=base[k]
    ed=tuple(map(parse,state["head_support"]["second"]))
    if state["region"]=="west":
        poly=HEAD.clip(ed,(Q(1),Q(0)),delta)
    else:
        poly=HEAD.clip(ed,(Q(-1),Q(0)),Q(0))
        poly=HEAD.clip(poly,(Q(0),Q(-1)),-Q(".255")+delta)
    change=base[:k]+((n,c+delta),)+base[k+1:]
    first=tuple(map(parse,state["head_support"]["first"]))
    assert all(max(sum(x*y for x,y in zip(a[:2],u,strict=True))for u in first)+
               max(sum(x*y for x,y in zip(a[2:4],v,strict=True))for v in poly)<=q
               for a,q in change)
    return change


def replay(region,gap):
    clock=perf_counter()
    ctx.prec=350
    state=json.loads((F/f"three_cell_d900_two_phase_{region}_head_0920.json").read_text())
    price=json.loads((F/f"three_cell_d900_two_phase_{region}_price_0920.json").read_text())
    assert state["region"]==region
    k=2 if region=="west" else 7
    base=verify_geometry(state)
    assert base[k][0]==tuple(Q(x)for x in (
        (0,0,1,0,0,0,0,0,0,0)if region=="west"else(0,0,0,-1,0,0,0,0,0,0)))
    T,d,ell,err,M=verify_quadratic(state,price)
    lhs,rhs=map(parse,state["verified_root"])
    support=JointSupport(36,92,186,M)
    theta=[]
    assert len(state["axis_receipts"])==10
    for j,(neg,pos) in enumerate(state["axis_receipts"]):
        assert parse(neg["direction"])==tuple(-t for t in T[j])
        assert parse(pos["direction"])==T[j]
        assert replay_query(support,neg,base,D)<=enclose(-lhs[j])
        assert replay_query(support,pos,base,D)<=enclose(rhs[j])
        theta.append(tuple(shift(v["ineq_multipliers"],k) for v in (neg,pos)))
    old=tree(state,lhs,rhs)
    rows=[]
    for row in state["frontier"]:
        l,u=old[row["id"]]
        direction,cost0=cost(T,d,l,u,ell)
        query=dict(row["query"], direction=list(map(str,direction)))
        constraints=base+tuple(zip(T,u,strict=True))+tuple((tuple(-e for e in t),-q)for t,q in zip(T,l,strict=True))
        base_bound=up(replay_query(support,query,constraints,D))+cost0+err+Q(price["intercept"])
        m=query["ineq_multipliers"]
        rows.append((row["id"],base_bound,shift(m,k),tuple(shift(m,i)for i in range(len(base),len(base)+20))))
    print(region,"baseline upper",float(max(r[1] for r in rows)),"elapsed",perf_counter()-clock,flush=True)
    valid_base(state,base,k,gap)
    newlo=tuple(x-a*gap for x,(a,b) in zip(lhs,theta,strict=True))
    newup=tuple(x+b*gap for x,(a,b) in zip(rhs,theta,strict=True))
    now=tree(state,newlo,newup)
    maximum=max((base_gain+bound_shift(d,*now[leaf],*old[leaf],w,gap,move),leaf)
                for leaf,base_gain,move,w in rows)
    assert maximum[0]<-RIGHT
    surplus=verify_d900_piecewise_chord(LEFT,RIGHT)
    print(region,"transport delta",str(gap),"upper",float(maximum[0]),
          "chord surplus",float(surplus),"leaves",len(rows),"elapsed",perf_counter()-clock,flush=True)
    return maximum[0]


def verify_signed_annulus(full_annulus=False):
    from check_three_cell_d900_binary_annulus import verify
    ctx.prec=300
    entry=json.loads((F/"three_cell_d900_binary_annulus.json").read_text())
    assert Q(entry["rate"])==Q(".920") and Q(entry["margin"])==Q(".00283")
    if full_annulus:
        verify(entry)
    lam,xi,y0,v0=map(lambda k:Q(entry[k]),("lam","xi","y1min","contrast_min"))
    assert lam>xi>0
    allowance=Q(".00069")
    cap=lam*y0+xi*v0-allowance
    assert cap==Q("4520716151839/4000000000000")
    assert (cap-2*xi*Q(".3076"))/(lam-xi)>Q(".20216")
    verify_quadratic_cap()
    verify_curvature(Q(".892"),Q(".920"),Q("9/5"),1024)
    surplus=verify_scaled_chord(Q(".892"),Q(".920"),Q(0),Q(".00283")-allowance,Q("9/5"))

    # Exact balanced widths on survival-coordinate intervals. Within the first
    # and second regions, interchange the first two labels with weight 1/25.
    edges=(Q(1),Q(2,3),Q(1,3)+Q(".06"),Q(".06"),Q(0))
    eps=Q(1,25)
    p=((1-eps,eps,0),(eps,1-eps,0),(0,0,1),(eps,1-eps,0))
    assert tuple(sum((a-b)*z[i]for a,b,z in zip(edges[:-1],edges[1:],p,strict=True))
                 for i in range(3))==(Q(1,3),)*3
    phi=directions()[0]
    def integr(s):
        if s in (0,1):
            return enclose(0)
        t=-enclose(s).log()
        H=laguerre_values(t,len(phi))
        return sum(enclose(a*s)*(H[j-1]-H[j])for j,a in enumerate(phi,1))
    e=tuple(map(integr,edges))
    values=tuple(sum(enclose(z[i])*(b-a)for a,b,z in zip(e[:-1],e[1:],p,strict=True))
                 for i in range(3))
    x,y=values[0],-values[2]
    assert x>values[1]>-y and x<enclose(Q(".3076"))
    assert x>enclose(Q(".29")) and enclose(Q(".2045"))<y<enclose(Q(".205"))
    assert enclose(lam-xi)*y+enclose(2*xi)*x>enclose(cap+Q(".0036"))
    assert enclose(Q(".0202"))<enclose(1-sum((a-b)*sum(k*k for k in z)
                                          for a,b,z in zip(edges[:-1],edges[1:],p,strict=True)))
    print("annulus cap normal",str(2*xi),str(lam-xi),"threshold",str(cap),
          "chord surplus",float(surplus),"attained head",float(x.mid()),float(y.mid()),flush=True)
    return cap

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case",choices=("west","top","annulus"))
    parser.add_argument("--full-annulus",action="store_true")
    args=parser.parse_args()
    if args.case in (None,"west"):
        assert replay("west",Q(".0075"))<-Q(".0002676")
    if args.case in (None,"top"):
        assert replay("top",Q(".001"))<-Q(".0002505")
    if args.case in (None,"annulus"):
        verify_signed_annulus(args.full_annulus)

if __name__=="__main__":
    main()
