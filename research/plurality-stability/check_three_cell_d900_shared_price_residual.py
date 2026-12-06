"""Directed norm, template centers, and panel actions for a shared D900 residual direction."""

import argparse
from fractions import Fraction as Q
import json
from math import factorial
from pathlib import Path

from flint import arb,ctx
from check_three_cell_d900_joint_moment_0920 import directions
from check_three_cell_d900_positive_ray_high_0920 import load_xz
from check_three_cell_d900_rank_ray_0920 import load_inputs
from check_three_cell_radial_residual_price import laguerre_values
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_d900_positive_radial_residual_0920 import weighted_mass
from check_three_cell_d900_positive_upper_right_0920 import verified_radial_row
from three_cell_radial_angular_rank_probe import make_rank_probe

RATE=Q(".92")
RADIAL_ORDER=64
NORM_ORDER=186
RATIOS=(Q(".804"),Q(".799"))



def table_dot(weights,table):
    return [sum(a*b for a,b in zip(weights,u,strict=True))
            for u in zip(*table,strict=True)]


def inner(table,rows):
    return sum(a*b for u,v in zip(table,rows,strict=True)for a,b in zip(u,v,strict=True))


def high_price_inputs():
    pos=load_xz("three_cell_d900_positive_ray_high_0920.json.xz")
    _,negative=load_inputs()
    corner=load_xz("three_cell_d900_positive_corner_prices_0920.json.xz")
    upper_right=load_xz("three_cell_d900_positive_upper_right_0920.json.xz")
    out=pos["prices"]+[negative,*corner[:2],*upper_right["prices"]]
    assert len(out)==10
    return out


def radial_action(edges,t,u,price):
    theta=tuple(tuple(map(Q,row))for row in price["theta"])
    c0,e=Q(price["c"]),Q(price["tail"])
    c=c0-e
    rows=verified_radial_row(c0,e,theta)
    N=RADIAL_ORDER
    E=tuple(tuple(enclose(e)*(v[j-1]-v[j])for j in range(1,N+1))
            for e,v in zip(edges[:-1],map(lambda x:laguerre_values(x,N),t),strict=True))+((arb(0),)*N,)
    LM=tuple(tuple(b-a for a,b in zip(x,y,strict=True))for x,y in zip(E[:-1],E[1:],strict=True))
    proj=[tuple(sum(enclose(q)*b for q,b in zip(col,row,strict=True))for row in LM)
          for col in directions()]
    probe_u=[table_dot(a,u)for a in proj]
    weighted_probe=[tuple(sum(enclose(b)*k for b,k in zip(row,col,strict=True))
                          for col in zip(*probe_u,strict=True))for row in theta]
    lu=tuple(table_dot(l,u)for l in zip(*LM,strict=True))
    mass=[]
    for k,a in enumerate(t):
        b=t[k+1] if k+1<len(t) else None
        mass.append(sum(d*weighted_mass(a,b,enclose(lo),None if hi is None else enclose(hi),origin)
                        for lo,hi,d,origin in rows))
    return [[enclose(c)*M*x-sum(a*enclose(RATE**(2*(j+1)))*v[i]
                      for j,(a,v) in enumerate(zip(curr,lu,strict=True)))+
             sum(a[k]*v[i]for a,v in zip(proj,weighted_probe,strict=True))
             for i,x in enumerate(u[k])]
             for k,(curr,M) in enumerate(zip(LM,mass,strict=True))]


def angular_action(edges,t,u,m,polar):
    d=1-RATE**2
    nodes=tuple(x/enclose(d)for x in t)
    sigma=2/(m*arb.pi())**2
    D=[arb(0) for _ in u]
    D0=[arb(0) for _ in u]
    modes=[]
    for n in range(m,polar+1,2):
        shape=1+arb(n)/2
        norm=shape.gamma()
        tail=[node.gamma_upper(shape)/norm for node in nodes]+[arb(0)]
        weights=[a-b for a,b in zip(tail[:-1],tail[1:],strict=True)]
        coeff=sigma*enclose(d*RATE**n)*norm**2/(factorial((n-m)//2)*factorial((n+m)//2))
        D=[x+coeff*y for x,y in zip(D,weights,strict=True)]
        if n<=NORM_ORDER:
            D0=[x+coeff*y for x,y in zip(D0,weights,strict=True)]
        modes.append((coeff,weights,table_dot(weights,u)))
    mass=sum(D0)
    rank=make_rank_probe(RATE,NORM_ORDER,m,mass,edges)
    norm_mean=[x/mass.sqrt() for x in D0]
    response=[a-rank.center_coefficient*b for a,b in zip(rank.masses,D0,strict=True)]
    U=table_dot(norm_mean,u)
    V=table_dot(response,u)
    alpha=enclose(rank.alpha)
    lam=enclose(RATIOS[m-1])
    rows=[[(a-alpha*b)*z-sum(c*W[k]*T[i]for c,W,T in modes)
             +alpha*norm_mean[k]*U[i]+lam*response[k]*V[i]
             for i,z in enumerate(u[k])]
             for k,(a,b) in enumerate(zip(D,D0,strict=True))]
    tail=sigma*enclose((1+RATE)*RATE**(polar+1))
    return rows,tail.upper()


def run(packet,polar=198,*,with_centers=True):
    ctx.prec=420
    assert polar>=NORM_ORDER
    edges=tuple(map(Q,packet["edges"]))
    assert edges[0]==1 and edges[-1]==0 and all(a>b for a,b in zip(edges[:-1],edges[1:],strict=True))
    t=tuple(-enclose(x).log()for x in edges[:-1])
    tables=tuple(tuple(tuple(map(Q,row))for row in mode)for mode in packet["directions"])
    assert len(tables)==3 and all(len(table)==len(t) for table in tables)
    assert all(len(row)==3 for mode in tables for row in mode)
    weights=tuple(a-b for a,b in zip(edges[:-1],edges[1:],strict=True))
    assert all(sum(x*y for x,y in zip(col,weights,strict=True))==0
               for col in zip(*tables[0],strict=True))
    assert all(sum(row)==0 for row in tables[0])
    u=tuple([[enclose(x)for x in row]for row in mode]for mode in tables)
    prices=high_price_inputs()
    assert len({Q(p["c"])for p in prices})==len({Q(p["tail"])for p in prices})==1
    assert all(p["theta"]==prices[0]["theta"]for p in prices)
    assert all(Q(p["rate"])==RATE and p["resolution"][3]==NORM_ORDER for p in prices)
    r0=radial_action(edges,t,u[0],prices[0])
    a1,tail1=angular_action(edges,t,u[1],1,polar)
    a2,tail2=angular_action(edges,t,u[2],2,polar)
    result=(r0,a1,a2)
    tails=(arb(0),tail1,tail2)
    bds=tuple(enclose(max(abs(x)for row in mode for x in row))for mode in tables)
    tail_cross=(0,*(2*b*mass for b,mass in zip(bds[1:],tails[1:],strict=True)))
    energies=[inner(v,rows)for v,rows in zip(u,result,strict=True)]
    norm_error=sum(3*a*b for a,b in zip(tail_cross,bds,strict=True))
    norm=(sum(energies)+arb(0).union(norm_error.upper())).upper()
    assert norm>0
    thresholds=[]
    if with_centers:
        assert len({tuple(p["edges"]) for p in prices})==1
    for p in (prices if with_centers else ()):
        pe=tuple(map(Q,p["edges"]))
        ix=tuple(next(i for i,(l,r) in enumerate(zip(pe[:-1],pe[1:],strict=True))if l>=x>r)
                 for x in edges[:-1])
        assert all(pe[i+1]<=x for x,i in zip(edges[1:],ix,strict=True))
        g=[[enclose(Q(x))for x in p["template"][i]]for i in ix]
        psi=[[[enclose(Q(x,2**24))for x in P[i]] for i in ix]for P in p["price"]["probes"][:2]]
        norm_b=tuple(max(abs(a).upper()for row in v for a in row)for v in psi)
        error=sum(3*a*b for a,b in zip(tail_cross[1:],norm_b,strict=True))
        center=sum(inner(v,row) for v,row in zip((g,*psi),result,strict=True))
        center=center+(-error).union(error)
        center_lo=Q(int((center.lower()*2**42).floor().unique_fmpz())-1,2**42)
        center_hi=Q(int((center.upper()*2**42).ceil().unique_fmpz())+1,2**42)
        assert enclose(center_lo)<center<enclose(center_hi)
        thresholds.append((str(center_lo),str(center_hi)))
    q_dyad=Q(int((norm*2**42).ceil().unique_fmpz())+1,2**42)
    q_lower=Q(int((sum(energies).lower()*2**42).floor().unique_fmpz())-1,2**42)
    assert enclose(q_lower)<sum(energies)
    assert norm<enclose(q_dyad)
    print("verified residual norm upper",str(q_dyad),float(q_dyad),flush=True)
    print("finite norm contributions",list(map(float,energies)),
          "norm tail",float(norm_error),"feature tail",float(6*sum(tail_cross[1:])),flush=True)
    print("template center enclosures",[[float(Q(a)),float(Q(b))]for a,b in thresholds],flush=True)
    physical_tail=(6*sum(tail_cross[1:])).upper()
    tail_q=Q(int((physical_tail*2**42).ceil().unique_fmpz())+1,2**42)
    assert physical_tail<enclose(tail_q)
    return {"q_lower":str(q_lower),"q_upper":str(q_dyad),"centers":thresholds,"physical_tail":str(tail_q)}


def combined(first,second,sign):
    assert first["edges"]==second["edges"] and sign in (-1,1)
    U=first["directions"]
    V=second["directions"]
    return {"edges":first["edges"],"directions":[
        [[str(Q(a)+sign*Q(b)) for a,b in zip(row,col,strict=True)]
         for row,col in zip(A,B,strict=True)]
        for A,B in zip(U,V,strict=True)]}


def paired(first,second,polar):
    a=run(first,polar)
    b=run(second,polar)
    plus=run(combined(first,second,1),polar,with_centers=False)
    minus=run(combined(first,second,-1),polar,with_centers=False)
    left=(Q(plus["q_lower"])-Q(minus["q_upper"]))/4
    right=(Q(plus["q_upper"])-Q(minus["q_lower"]))/4
    midpoint=(left+right)/2
    radius=(right-left)/2
    assert radius>=0
    gram_upper=[[Q(a["q_upper"])+radius,midpoint],[midpoint,Q(b["q_upper"])+radius]]
    print("Gram off-diagonal bracket",float(left),float(right),"Gram upper",
          [list(map(float,row))for row in gram_upper],flush=True)
    return {"directions":[a,b],"gram_upper":[list(map(str,row))for row in gram_upper],
            "gram_off_diagonal":[str(left),str(right)]}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=Path(__file__).with_name(
        "three_cell_d900_shared_price_residual_inputs.json"))
    parser.add_argument("--polar",type=int,default=198)
    parser.add_argument("--output",type=Path)
    parser.add_argument("--second",type=Path)
    args=parser.parse_args()
    first=json.loads(args.input.read_text())
    if "edge_schema" in first:
        assert first["edge_schema"]==1 and args.second is None
        result=paired(first["top_right"],first["low_y"],args.polar)
    elif args.second is not None:
        result=paired(first,json.loads(args.second.read_text()),args.polar)
    else:
        result=run(first,args.polar)
    if args.output is not None:
        args.output.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
