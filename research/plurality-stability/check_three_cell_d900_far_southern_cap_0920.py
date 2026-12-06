
"""Directed proof of the complete far southern .920 head cap."""
import argparse
import json
import lzma
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

from flint import ctx
from check_three_cell_d900_joint_observer_support import ObserverSupport
from check_three_cell_d900_positive_corner_0920 import phases
from check_three_cell_d900_positive_ray_high_0920 import positive_geometry,load_xz,inverse
from check_three_cell_d900_positive_upper_right_0920 import law_head
from check_three_cell_d900_rank_low_classifier_0920 import replay_query
from check_three_cell_d900_rank_ray_0920 import load_inputs
from check_three_cell_d900_shared_price_residual import high_price_inputs,run
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord

SOURCE=Path(__file__).resolve().parent


def as_q(xs):
    return tuple(map(Q,xs))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def upper_q(value,shift=38):
    step=2**shift
    q=Q(int((value.upper()*step).ceil().unique_fmpz())+1,step)
    assert value<enclose(q)
    return q


def metric(price):
    diag,linear,fixed=phases(price)
    theta=tuple(as_q(row)for row in price["theta"])
    Q0=[tuple((2 if i%2==j%2 else -1)*theta[i//2][j//2]if j<4 else Q(0)
              for j in range(16))for i in range(4)]
    Q0.extend(tuple(d if i+4==j else Q(0) for j in range(16))for i,d in enumerate(diag))
    eta=tuple(as_q(row)for row in price["price"]["eta"])
    lrd=tuple((a[i]-a[i+1])/2**24 for a in eta for i in range(2))
    lang=tuple(Q(round(float(x)*10**12),10**12)for x in linear)
    eps=sum((x-enclose(u)).abs_upper()for x,u in zip(linear,lang,strict=True))
    c0=Q(round(float(fixed)*10**12),10**12)
    eps+=(enclose(c0)-fixed).abs_upper()
    assert eps<enclose(Q("1e-8"))
    return tuple(Q0),lrd+lang,c0+Q(price["intercept"])+Q("1e-8")


def geometry(normal,center,cap):
    packet=load_xz("three_cell_d900_positive_ray_high_0920.json.xz")
    state,_=load_inputs()
    G=positive_geometry(packet["head"],state)
    return G[:22]+((tuple(Q(j==3)for j in range(16)),Q(".14")),
                    (tuple(-a for a in normal),-cap-dot(normal,center)))


def replay(packet):
    clock=perf_counter()
    ctx.prec=420
    prices=high_price_inputs()
    index=packet["price"]
    assert index==0
    p=prices[index]
    q,ell,off=metric(p)
    axes=tuple((as_q(a),Q(d))for a,d in packet["axes"])
    assert len(axes)==16 and all(d>0 and len(a)==16 for a,d in axes)
    assert all(q[i][j]==sum(d*a[i]*a[j]for a,d in axes)for i in range(16)for j in range(16))
    transform=inverse(tuple(v for v,d in axes))
    n,center=as_q(packet["normal"]),as_q(packet["center"])
    cap=Q(packet["cap"])
    conf=packet["probe"]
    actual=run(conf,198)
    assert json.dumps(actual)==json.dumps(packet["gram"])
    support=ObserverSupport(96,150,198,(conf,),p)
    v=Q(packet["shift"])
    assert v>=0
    off+=2*v*Q(actual["centers"][index][1])+v*v*Q(actual["q_upper"])
    constraints=tuple((h+(Q(0),),c)for h,c in geometry(n,center,cap))
    proofs=[]
    for j,row in enumerate(packet["steps"]):
        intervals=[]
        for (u,d),lo,hi in zip(axes,row["bounds"][::2],row["bounds"][1::2],strict=True):
            endpoints=[]
            for rec,sign in ((lo,-1),(hi,1)):
                assert as_q(rec["direction"])==tuple(sign*w for w in u)+(Q(0),)
                endpoints.append(sign*upper_q(replay_query(support,rec,constraints,2**34)))
            assert endpoints[0]<=endpoints[1]
            intervals.append(tuple(endpoints))
        if j==0:
            norms=[max(abs(a),abs(b))for a,b in intervals]
            assert all(sum(abs(x)*y for x,y in zip(row,norms,strict=True))<1 for row in transform)
        const=off-sum(d*l*u for (_,d),(l,u) in zip(axes,intervals,strict=True))
        slope=tuple(ell[k]+sum(d*a[k]*(l+u)for (a,d),(l,u) in zip(axes,intervals,strict=True))
                    for k in range(16))+(-2*v,)
        rec=dict(row["result"],direction=list(map(str,slope)))
        bound=upper_q(replay_query(support,rec,constraints,2**34))+const
        print("directed stage",j,"upper",float(bound),"elapsed",perf_counter()-clock,flush=True)
        proofs.append(dict(intervals=[list(map(str,f))for f in intervals],
                           slope=list(map(str,slope)),constant=str(const),bound=str(bound)))
        constraints+=((tuple(-e for e in slope),const+Q(".0003")),)
    assert cap==Q(".096") and bound<-Q(".00154"),float(bound)
    surplus=verify_d900_piecewise_chord(Q(".000607"),Q(".000300"))
    print("full cap",str(cap),"right endpoint gain upper",float(bound),"chord surplus",float(surplus),flush=True)
    return proofs

def attained_witness(packet):
    ctx.prec=500
    h=law_head(packet["law"])
    n,c=as_q(packet["normal"]),as_q(packet["center"])
    cap=Q(packet["cap"])
    dot_product=lambda a,b:sum(enclose(q)*x for q,x in zip(a,b,strict=True))
    for u,b in geometry(n,c,cap):
        assert dot_product(u,h)<enclose(b)
    value=dot_product(n,tuple(x-enclose(y)for x,y in zip(h,c,strict=True)))
    assert value>enclose(Q(".09744"))
    raw=json.loads((SOURCE/"three_cell_d900_observer_head_gate_0920.json").read_text())
    first=[Q(0)]*16
    for k,j in raw["query"]["ineq_multipliers"]:
        assert 0<=k<32 and j>0
        first[k%16]+=Q(-j if k<16 else j,2**34)
    L1=dot_product(first,h)-enclose(Q(raw["support_cap"]))
    assert L1<0
    second=json.loads((SOURCE/"three_cell_d900_southern_observer_0920.json").read_text())["plane"]
    L2=dot_product(as_q(second["head_normal"]),h)-enclose(Q(second["constant"]))
    assert L2<0
    print("balanced width-law cap height",float(value.lower()),
          "first and second observer projections",float(L1.upper()),float(L2.upper()),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-price",action="store_true")
    args=parser.parse_args()
    with lzma.open(SOURCE/"three_cell_d900_far_southern_cap_0920.json.xz","rt")as file:
        packet=json.load(file)
    if args.full_price:
        from check_three_cell_d900_angular_rank_one_0920 import price_intercept
        price=high_price_inputs()[packet["price"]]
        price_intercept(price,tuple(price["resolution"]))
    replay(packet)
    attained_witness(packet)


if __name__=="__main__":
    main()
