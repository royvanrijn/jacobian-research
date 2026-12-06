"""Verify the complete low-positive observer superlevels using shared conditional support."""
import argparse
from fractions import Fraction as Q
import json
from itertools import product
from pathlib import Path

from flint import ctx
from check_three_cell_d900_positive_ray_high_0920 import load_xz,positive_geometry
from check_three_cell_d900_rank_low_classifier_0920 import JointSupport,replay_query
from check_three_cell_d900_rank_ray_0920 import load_inputs
from check_three_cell_d900_positive_corner_0920 import phases
from check_three_cell_d900_positive_upper_right_0920 import tail_ellipsoid_upper,SCOPES,law_head
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord
from check_three_cell_d900_observer_head_gate_0920 import SOURCE,affine_gate
from check_three_cell_d900_angular_rank_one_0920 import price_intercept

DEN=2**34
ROOT=Path(__file__).resolve().parent


def read(name,root=SOURCE):
    return json.loads((root/name).read_text())


def basis(i):
    return tuple(Q(int(i==j))for j in range(16))


def up(x):
    den=2**38
    q=Q(int((x.upper()*den).ceil().unique_fmpz())+1,den)
    assert x<enclose(q)
    return q


def verify(packet,*,full_observer=False,full_price=False):
    ctx.prec=330
    gate=read("three_cell_d900_observer_head_gate_0920.json")
    bank=load_xz("three_cell_d900_positive_upper_right_0920.json.xz")
    certified=read("three_cell_d900_shared_price_residual_enclosures.json")
    ratio=tuple(map(Q,gate["query"]["direction"]))
    assert ratio==(Q(0),)*16+(Q(-1),Q(0))
    plane=list(ratio[:16])
    for k,j in gate["query"]["ineq_multipliers"]:
        assert 0<=k<32 and j>0
        plane[k%16]+=Q(-j if k<16 else j,DEN)
    v=tuple(plane)
    cap=Q(gate["support_cap"])
    if full_observer:
        from check_three_cell_d900_joint_observer_support import ObserverSupport
        from check_three_cell_d900_shared_price_residual import high_price_inputs,paired
        data=read("three_cell_d900_shared_price_residual_inputs.json")
        probes=(data["top_right"],data["low_y"])
        assert json.dumps(paired(*probes,gate["polar"]))==json.dumps(certified)
        check=ObserverSupport(gate["width_order"],gate["radial_order"],gate["polar"],probes,
                              high_price_inputs()[0])
        vv,uu=affine_gate(gate["query"],check)
        assert v==vv and uu<=cap

    ph=load_xz("three_cell_d900_positive_ray_high_0920.json.xz")
    state,_=load_inputs()
    G=positive_geometry(ph["head"],state)
    assert len(G)==23 and G[-1]==(tuple(-x for x in basis(3)),Q("-.14"))
    ends=tuple(map(Q,SCOPES["full"][0]))
    G=G[:22]+((basis(3),Q(".14")),(basis(0),ends[1]),(tuple(-x for x in basis(0)),-ends[0]),
              (basis(1),ends[3]),(tuple(-x for x in basis(1)),-ends[2]))
    t0=Q(packet["reference_threshold"])
    assert t0==Q(gate["threshold"])
    K=G+((tuple(-x for x in v),-cap-t0),)
    gate_index=len(G)
    check=JointSupport(packet["width"],packet["radial"],186)
    assert tuple(map(Q,packet["direct"]["direction"]))==v
    maximum=up(replay_query(check,packet["direct"],G,DEN))-cap
    assert maximum<Q(".019")
    box=[]
    multipliers=[]
    for i in range(2,16):
        lo,hi=packet["coordinates"][2*(i-2):2*(i-2)+2]
        bounds=[]
        shifts=[]
        for rec,s in ((lo,-1),(hi,1)):
            assert rec["coordinate"]==i and tuple(map(Q,rec["direction"]))==tuple(s*x for x in basis(i))
            bounds.append(s*up(replay_query(check,rec,K,DEN)))
            shifts.append(sum(Q(l,DEN)for k,l in rec["ineq_multipliers"]if k==gate_index))
        assert bounds[0]<=bounds[1]
        box.append(tuple(bounds))
        multipliers.append(tuple(shifts))
    assert len(packet["coordinates"])==28
    assert [r["name"]for r in packet["conclusions"]]==["full","upper right"]
    results=[]
    for j,witness in enumerate(packet["conclusions"]):
        name=witness["name"]
        price=bank["prices"][j]
        assert price["first_scope_name"]==name
        x,left,right=SCOPES[name]
        domain=tuple(map(Q,x))
        assert domain==tuple(map(Q,price["first_scope"]))
        if full_price:
            price_intercept(price,tuple(price["resolution"]))
        a=Q(witness["threshold"])
        assert a==Q((".0052",".0038")[j])<t0
        delta=t0-a
        h=tuple(map(Q,price["head_center"]))[2:]
        theta=Q(price["theta"][1][1])
        new=tuple((u-left_slope*delta-c,v+right_slope*delta-c)
                  for (u,v),(left_slope,right_slope),c in zip(box,multipliers,h,strict=True))
        angle=phases(price)
        d=angle[0]
        r0=max(2*theta*(p*p-p*r+r*r)for p,r in product(*new[:2]))
        r2=r0+sum(weight*max(p*p,r*r)for weight,(p,r)in zip(d,new[2:],strict=True))
        q=Q(certified["gram_upper"][0][0])
        assert q>0
        center=Q(certified["directions"][0]["centers"][8+j][1])
        charge=max(a-center,Q(0))**2/q
        upper=(tail_ellipsoid_upper(price,domain,r2,angle)-enclose(charge)).upper()
        assert upper<enclose(-Q(right)),(name,float(upper))
        surplus=verify_d900_piecewise_chord(Q(left),Q(right))
        assert surplus>0
        print(name,"whole gate",str(a),"radius squared",float(r2),".920 upper",float(upper),
              "chord surplus",float(surplus),flush=True)
        results.append({"name":name,"threshold":str(a),"radius_squared":str(r2),
                        "gain_upper":str(up(upper)),"right_reserve":right})

    # Show that the newly covered portion below the previous threshold is
    # attained within the balanced finite-width law. Refining every panel
    # realizes the same strict inequalities by ordinary widths.
    anchor=law_head(bank["law"])
    mix=tuple(enclose(Q(199,200))*h for h in anchor)
    for i,(l,u)in enumerate((ends[:2],ends[2:])):
        assert enclose(l)<mix[i]<enclose(u)
    ur=tuple(map(Q,SCOPES["upper right"][0]))
    for i,(l,u)in enumerate((ur[:2],ur[2:])):
        assert enclose(l)<mix[i]<enclose(u)
    assert all(sum(enclose(a)*h for a,h in zip(row,mix,strict=True))<enclose(b) for row,b in G)
    observer=sum(enclose(a)*h for a,h in zip(v,mix,strict=True))-enclose(cap)
    assert enclose(max(Q(w["threshold"]) for w in packet["conclusions"]))<observer<enclose(t0)
    print("new gate has a balanced width-law witness, observer",
          float(observer.lower()),float(observer.upper()),flush=True)
    return results


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-observer",action="store_true")
    parser.add_argument("--full-price",action="store_true")
    args=parser.parse_args()
    verify(read("three_cell_d900_observer_gate_inclusion_0920.json",ROOT),
           full_observer=args.full_observer,full_price=args.full_price)


if __name__=="__main__":
    main()
