"""Replay a complete southern, low-positive L2 observer superlevel."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from flint import ctx

from check_three_cell_d900_angular_rank_one_0920 import price_intercept
from check_three_cell_d900_joint_observer_support import ObserverSupport
from check_three_cell_d900_observer_gate_inclusion_0920 import basis,up
from check_three_cell_d900_observer_head_gate_0920 import read
from check_three_cell_d900_positive_corner_0920 import phases
from check_three_cell_d900_positive_ray_high_0920 import load_xz,positive_geometry
from check_three_cell_d900_positive_upper_right_0920 import law_head
from check_three_cell_d900_rank_low_classifier_0920 import JointSupport,replay_query
from check_three_cell_d900_rank_ray_0920 import load_inputs
from check_three_cell_d900_shared_price_residual import high_price_inputs,paired
from check_three_cell_d900_southern_directional_0920 import SCOPES
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord


DEN=2**34
ROOT=Path(__file__).resolve().parent


def parse(a):
    return tuple(map(Q,a))


def dot(v,h):
    return sum(enclose(a)*b for a,b in zip(v,h,strict=True))


def geometry(scope):
    ph=load_xz("three_cell_d900_positive_ray_high_0920.json.xz")
    state,_=load_inputs()
    G=positive_geometry(ph["head"],state)
    assert len(G)==23 and G[-1]==(tuple(-x for x in basis(3)),Q("-.14"))
    ends=parse(SCOPES[scope])
    return G[:22]+((basis(3),Q(".14")),(basis(0),ends[1]),(tuple(-x for x in basis(0)),-ends[0]),
                  (basis(1),ends[3]),(tuple(-x for x in basis(1)),-ends[2]))


def secant(price,state,box,threshold,center,norm):
    ctx.prec=350
    assert Q(price["rate"])==Q(".920") and price["resolution"][3]==186
    d_ang,s_ang,c_ang=phases(price)
    T=tuple(map(parse,state["axes"]))
    diag=parse(state["q_diagonal"])[:4]+d_ang
    theta=tuple(map(parse,price["theta"]))
    assert all(T[i][j]==int(i==j)for i in range(16)for j in range(16)if max(i,j)>=4)
    assert all(sum(diag[k]*T[k][i]*T[k][j]for k in range(4))==theta[i//2][j//2]*(2 if i%2==j%2 else -1)
               for i in range(4)for j in range(4))
    assert all(d>0 for d in diag)
    intervals=tuple((sum(min(a*l,a*u)for a,(l,u)in zip(row,box,strict=True)),
                     sum(max(a*l,a*u)for a,(l,u)in zip(row,box,strict=True)))for row in T)
    eta=tuple(tuple(Q(a,2**24)for a in x)for x in price["price"]["eta"])
    slope=tuple(enclose(row[i]-row[i+1])for row in eta for i in range(2))+s_ang
    rounded=tuple(Q(int((x.mid()*2**48).floor().unique_fmpz()),2**48)for x in slope)
    error=sum((x-enclose(a)).abs_upper()*enclose(max(abs(u),abs(v)))
              for x,a,(u,v)in zip(slope,rounded,box,strict=True))
    intercept=up(enclose(Q(price["intercept"]))+c_ang+error)
    assert threshold>center and norm>0
    charge=(threshold-center)**2/norm
    coeff=tuple(v+sum(d*(lo+hi)*row[k]for d,(lo,hi),row in zip(diag,intervals,T,strict=True))
                for k,v in enumerate(rounded))
    offset=intercept-charge-sum(d*lo*hi for d,(lo,hi) in zip(diag,intervals,strict=True))
    return coeff,offset,charge


def verify(packet,*,full_observer=False,full_price=False):
    ctx.prec=350
    row=packet["plane"]
    v=parse(row["head_normal"])
    cap=Q(row["constant"])
    assert row["axis"]==2
    probes=read("three_cell_d900_shared_price_residual_inputs.json")
    enclosure=read("three_cell_d900_shared_price_residual_enclosures.json")
    prices=high_price_inputs()
    if full_observer:
        pi=(probes["top_right"],probes["low_y"])
        check=ObserverSupport(72,64,198,pi,prices[0])
        assert check.upper(v+(Q(0),Q(-1)),parse(row["balance_multipliers"]))<enclose(cap)
        assert json.dumps(paired(*pi,198))==json.dumps(enclosure)

    check=JointSupport(72,128,186)
    state,_=load_inputs()
    checked_prices=set()
    for rec in packet["gates"]:
        ctx.prec=330
        name=rec["scope"]
        assert name in ("south","full")
        t=Q(rec["threshold"])
        G=geometry(name)
        K=G+((tuple(-a for a in v),-cap-t),)
        assert len(rec["coordinates"])==28
        for i,(l,u) in enumerate(map(parse,rec["box"]),2):
            assert l<=u
            for witness,s,y in zip(rec["coordinates"][2*(i-2):2*(i-2)+2],(-1,1),(l,u),strict=True):
                assert tuple(map(Q,witness["direction"]))==tuple(s*a for a in basis(i))
                assert replay_query(check,witness,K,DEN)<enclose(s*y)
        u0,u1,u2,u3=parse(SCOPES[name])
        box=((u0,u1),(u2,u3))+tuple(map(parse,rec["box"]))
        assert len(box)==16
        selected=rec["selected"]
        j=selected["price"]
        price=prices[j]
        if full_price and j not in checked_prices:
            price_intercept(price,tuple(price["resolution"]))
            checked_prices.add(j)
        norm=Q(enclosure["gram_upper"][1][1])
        center=Q(enclosure["directions"][1]["centers"][j][1])
        g,c,charge=secant(price,state,box,t,center,norm)
        assert parse(selected["query"]["direction"])==g and Q(selected["offset"])==c
        price_check=check if name=="south" else JointSupport(256,256,186)
        value=replay_query(price_check,selected["query"],K,DEN)+enclose(c)
        assert value<enclose(Q(selected["upper"]))
        left,right=map(Q,(".0010090",".000200")if name=="south"else(".000607",".000285"))
        assert value<enclose(-right)
        surplus=verify_d900_piecewise_chord(left,right)
        assert surplus>0
        print(name,"L2 lower",float(t),"conditional price",j,"charge",float(charge),
              "right upper",float(value.upper()),"chord surplus",float(surplus),flush=True)

    ctx.prec=350
    h=law_head(packet["law"])
    assert all(dot(a,h)<enclose(b)for a,b in geometry("south"))
    p=dot(v,h)-enclose(cap)
    assert p>enclose(Q(".009"))
    old=read("three_cell_d900_observer_head_gate_0920.json")
    normal=[Q(0)]*16
    for i,j in old["query"]["ineq_multipliers"]:
        normal[i%16]+=Q(-j if i<16 else j,DEN)
    old_gate=dot(normal,h)-enclose(Q(old["support_cap"]))
    assert old_gate<0
    print("strict balanced width-law witness, L2 head gate",float(p.lower()),
          "L1 head gate",float(old_gate.upper()),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-observer",action="store_true")
    parser.add_argument("--full-price",action="store_true")
    args=parser.parse_args()
    packet=json.loads((ROOT/"three_cell_d900_southern_observer_0920.json").read_text())
    verify(packet,full_observer=args.full_observer,full_price=args.full_price)


if __name__=="__main__":
    main()
