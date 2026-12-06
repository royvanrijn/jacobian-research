"""Directed common-width pricing for signed phase faces of the .920 central head."""
import argparse
from fractions import Fraction as Q
import json
import lzma
from time import perf_counter

from flint import ctx

from check_three_cell_d900_angular_rank_one_0920 import ROOT, angular_row_mass
from check_three_cell_d900_angular_variance_0920 import replay_price
from check_three_cell_d900_far_southern_cap_0920 import upper_q
from check_three_cell_d900_signed_middle_0920 import (
    as_flint, as_q, dot, exact_vertex_walk,
)
from check_three_cell_d900_two_phase_west_head_0920 import (
    JointSupport, replay_query, verify_quadratic,
)
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord


RESERVE = Q(".00023")
PRICE_DEN = 2**24
SUPPORT_DEN = 2**34


def head_constraints(scope):
    physical = tuple(map(as_q, scope["physical"]))
    assert len(physical)==4
    first_x,first_y=physical[:2]
    assert Q(".172")<=first_x[0]<first_x[1]<=Q(".201")
    assert Q(".166")<=first_y[0]<first_y[1]<=Q(".196")
    assert all(-2<=lo<hi<=2 for lo,hi in physical)
    unit=tuple(tuple(Q(int(i==j)) for j in range(10)) for i in range(10))
    guards=[]
    for j,(lo,hi) in enumerate(physical):
        guards.extend(((tuple(-x for x in unit[j]),-lo),(unit[j],hi)))
    for mode,label,side,bound in scope["phase"]:
        assert mode in (1,2) and 0<=label<3
        assert side in ("upper","lower") and -2<=Q(bound)<=2
        sign={"upper":1, "lower":-1}[side]
        j=4+3*(mode-1)+label
        guards.append((tuple(sign*x for x in unit[j]),sign*Q(bound)))
    assert scope["phase"]
    return tuple(guards)


def support(check,query,direction,guards):
    assert as_q(query["direction"])==tuple(direction)
    return upper_q(replay_query(check,query,guards,SUPPORT_DEN))


def verify(record,west,source,cached_price=False):
    axis,weights,_,_,mass_bounds=verify_quadratic(source,west)
    price=record["price"]
    assert all(price[key]==west[key] for key in ("rate","alpha","theta","modes"))
    assert price["resolution"][3]==186
    if not cached_price:
        replay_price(price)
    ctx.prec=420
    guards=head_constraints(record["scope"])
    mesh,radial=record["axis_order"]
    check=JointSupport(mesh,radial,186,mass_bounds)
    assert len(record["axis_prices"])==20
    intervals=[]
    for j,row in enumerate(axis):
        a,b=record["axis_prices"][2*j:2*j+2]
        lo=-support(check,a,tuple(-v for v in row),guards)
        hi=support(check,b,row,guards)
        assert lo<=hi
        intervals.append((lo,hi))
    slopes=[Q(0)]*10
    roof_offset=Q(0)
    active=[]
    for roof in record["roofs"]:
        group=tuple(roof["group"])
        size=len(group)
        assert size>0 and all(0<=j<10 for j in group)
        active.extend(group)
        normals=[tuple(Q(sign*int(j==i)) for j in range(size))
                 for sign in (1,-1) for i in range(size)]
        minimum,maximum=zip(*(intervals[j] for j in group),strict=True)
        caps=[*maximum,*(-x for x in minimum)]
        for row in roof["supports"]:
            normal=as_q(row["normal"])
            direction=tuple(sum(a*axis[i][j] for a,i in zip(normal,group,strict=True))
                            for j in range(10))
            normals.append(normal)
            caps.append(support(check,row["price"],direction,guards))
        vertices=exact_vertex_walk(tuple(tuple(map(as_flint,a)) for a in normals),
                                   tuple(map(as_flint,caps)),roof["seed"])
        slope=as_q(roof["slope"])
        for j,x in zip(group,slope,strict=True):
            slopes[j]=x
        values=[]
        for raw in vertices.values():
            v=tuple(Q(str(x)) for x in raw)
            values.append(sum(weights[j]*x*x for j,x in zip(group,v,strict=True))-dot(slope,v))
        roof_offset+=max(values)
        print("verified phase roof",group,len(vertices),"vertices",flush=True)
    assert sorted(active)==list(range(10))
    lam=as_q(record["outside_multipliers"])
    assert len(lam)==len(guards) and min(lam)>=0
    target=tuple(sum(w*normal[j] for w,(normal,_) in zip(lam,guards,strict=True))
                 -sum(w*a[j] for w,a in zip(slopes,axis,strict=True)) for j in range(10))
    head_slopes=tuple(enclose(Q(a-b,PRICE_DEN)) for row in price["price"]["eta"]
                      for a,b in zip(row[:-1],row[1:],strict=True))
    head_slopes+=tuple(enclose(Q(v,PRICE_DEN))*angular_row_mass(Q(".920"),186,m)
                       for m,line in enumerate(price["phase_price"],1) for v in line)
    rounding=2*sum((a-enclose(b)).abs_upper() for a,b in zip(head_slopes,target,strict=True))
    outside=roof_offset+sum(w*b for w,(_,b) in zip(lam,guards,strict=True))
    value=upper_q(enclose(Q(price["intercept"])+outside)+rounding)
    assert value<=Q(record["gain_upper"])<-RESERVE
    surplus=verify_d900_piecewise_chord(Q(".0006994055"),RESERVE)
    print("central phase face",record["scope"]["phase"],"gain upper",float(value),
          "same-profile chord surplus",float(surplus),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record",action="append")
    parser.add_argument("--cached-price",action="store_true")
    args=parser.parse_args()
    clock=perf_counter()
    west=json.loads((ROOT/"three_cell_d900_two_phase_west_price_0920.json").read_text())
    source=json.loads((ROOT/"three_cell_d900_two_phase_west_head_0920.json").read_text())
    with lzma.open(ROOT/"three_cell_d900_central_phase_price_0920.json.xz","rt") as file:
        entries=json.load(file)
    for name in args.record or entries:
        record=entries[name]
        verify(record,west,source,cached_price=args.cached_price)
        for extension in record.get("extensions",()):
            roofs=[dict(roof,seed=seed) for roof,seed in
                   zip(record["roofs"],extension["seeds"],strict=True)]
            transported=dict(record,scope=extension["scope"],roofs=roofs,
                             gain_upper=extension["gain_upper"])
            verify(transported,west,source,cached_price=True)
    print("verified signed phase pricing, seconds",perf_counter()-clock,flush=True)


if __name__=="__main__":
    main()
