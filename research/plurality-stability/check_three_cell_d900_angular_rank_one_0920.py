"""Verify the central .920 comparison retaining two extra weighted sine moments."""
import argparse
import json
from fractions import Fraction as Q
from itertools import product
from math import factorial
from pathlib import Path

from flint import arb, ctx

import check_three_cell_d900_corner_head_support as HEAD
from check_three_cell_d900_angular_variance_0920 import verified_first_box

from check_three_cell_d900_joint_moment_0920 import R, affine, complete, directions
from check_three_cell_d900_joint_moment_band import R0, chord
from check_three_cell_d900_single_price_obstruction_0920 import head, head_edges, parse_width
from check_three_cell_radial_angular_price_band import SCALE
from check_three_cell_radial_angular_price_secants import angular_row_mass, certify_price
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_sharp_angular_diagonal import sharp_rows
from check_three_cell_scaled_hermite_chord import (
    verify_curvature, verify_quadratic_cap, verify_scaled_chord,
)
from three_cell_radial_angular_rank_probe import make_rank_probe

ROOT=Path(__file__).resolve().parent


def reference_moments(edges,order):
    """Compute the 16 features of the exact rational width law."""
    law=json.loads((ROOT/"three_cell_d900_width_graph_obstruction_0920.json").read_text())
    assert Q(law["rate"])==R and tuple(map(Q,law["edges"]))==edges
    laws=[tuple((Q(w),tuple(map(Q,p))) for w,p in ring) for ring in law["laws"]]
    for ring in laws:
        assert sum(w for w,_ in ring)==1
        assert all(w>0 and len(p)==3 and min(p)>0 and sum(p)==1 for w,p in ring)
    mu=parse_width([[sum(w*p[i] for w,p in ring) for i in range(3)] for ring in laws],edges)
    physical=head(mu,head_edges(edges))
    d=enclose(1-R**2)
    cuts=[-enclose(e).log()/d for e in edges[:-1]]
    means=[]
    rank_moments=[]
    coefficients=[]
    for m in (1,2):
        mass=angular_row_mass(R,order,m)
        probe=make_rank_probe(R,order,m,mass,edges)
        weights=[arb(0) for _ in edges[1:]]
        for n in range(m,order+1,2):
            a=1+arb(n)/2
            g=a.gamma()
            scale=2*d*enclose(R)**n*g**2/(
                (m*arb.pi())**2*factorial((n-m)//2)*factorial((n+m)//2))
            tails=[t.gamma_upper(a)/g for t in cuts]+[arb(0)]
            weights=[v+scale*(x-y) for v,x,y in zip(weights,tails,tails[1:])]
        center=(arb(m)/3).sin_pi()
        profiles=[
            [sum(enclose(w)*((m*enclose(p[i])).sin_pi()-center) for w,p in ring)
             for ring in laws] for i in range(3)
        ]
        for col in profiles:
            means.append(sum(a*b for a,b in zip(weights,col,strict=True))/mass.sqrt())
            rank_moments.append(sum((u-probe.center_coefficient*v)*b
                 for u,v,b in zip(probe.masses,weights,col,strict=True)))
        coefficients.extend((probe.alpha,)*3)
    return (*physical,*means,*rank_moments),(*coefficients,*(Q(1),)*6)


def price_intercept(packet, resolution):
    assert Q(packet["rate"])==R
    edges=tuple(map(Q,packet["edges"]))
    assert edges[0]==1 and edges[-1]==0 and all(a>b for a,b in zip(edges,edges[1:]))
    g=tuple(tuple(map(Q,u)) for u in packet["template"])
    assert g[-1]==(0,0,0) and all(len(u)==3 and sum(u)==0 for u in g)
    masses=[a-b for a,b in zip(edges,edges[1:])]
    assert all(sum(a*b for a,b in zip(masses,col,strict=True))==0
               for col in zip(*g,strict=True))
    theta=tuple(tuple(map(Q,row)) for row in packet["theta"])
    schedule=((Q(0),Q(packet["c"])),)
    price=packet["price"]
    coeff=directions()
    ctx.prec=780
    comp=complete(R,coeff,sharp_rows(R,True),price,theta,schedule,edges,g,Q(packet["tail"]))
    assert resolution==tuple(packet["resolution"])
    phase=tuple(tuple(w) for w in packet["phase_price"])
    _,bound=certify_price((R,R,edges,0,price,schedule,Q(1),True,True,(Q(1),coeff),resolution),
                          radial_residual=comp,angular_rank=(phase[:2],phase[2:]))
    intercept=Q(packet["intercept"])
    assert bound<=intercept, (float(bound),float(intercept))
    return intercept,theta,price,phase,edges


def outside_phase(phase,diagonal,intervals):
    slopes=(Q(p,SCALE) for row in phase for p in row)
    return sum(max(w*x*x+t*x for x in b)
               for w,t,b in zip(diagonal,slopes,intervals,strict=True))


def replay_central():
    packet=json.loads((ROOT/"three_cell_d900_angular_rank_one_0920.json").read_text())
    resolution=(180,128,198,186,18)
    intercept,theta,price,phase,edges=price_intercept(packet,resolution)
    ctx.prec=500
    center=tuple(map(Q,packet["center"]))
    radius=Q(packet["radius"])
    assert len(center)==16 and radius==Q("1/100")
    intervals=tuple((a-radius,a+radius) for a in center)
    rho,diagonal=reference_moments(edges,resolution[3])
    for (lo,hi),value in zip(intervals,rho,strict=True):
        assert enclose(lo)<value<enclose(hi)
    first,second=[tuple((a,b-a,-b) for a,b in product(intervals[j],intervals[j+1]))
                  for j in (0,2)]
    outside=affine(product(first,second),price,theta)
    outside+=outside_phase(phase,diagonal,intervals[4:])
    reserve=Q("3/1000")
    assert Q(packet["reserve"])==reserve and intercept+outside<-reserve
    assert min(a[0] for a in first)>Q(".0259")
    chord()
    debit=Q("7.5")*(R-R0)**2/2
    assert debit==Q(".00294") < reserve
    print("rank-one 16-moment region, .920 gain upper",float(intercept+outside),
          "same-profile reserve",float(reserve-debit),flush=True)


def replay_low():
    packet=json.loads((ROOT/"three_cell_d900_rank_low_box_0920.json").read_text())
    resolution=(540,840,198,186,18)
    intercept,theta,price,phase,edges=price_intercept(packet,resolution)
    ctx.prec=500
    T,W=verified_first_box()
    W=HEAD.clip(W,(Q(-1),Q(0)),Q(0))
    W=HEAD.clip(W,(Q(0),Q(1)),Q(".08"))
    assert W
    assert min(a[0] for a in T)>Q(".0259")
    first,second=[tuple((a,b-a,-b) for a,b in polygon) for polygon in (T,W)]
    outside=affine(product(first,second),price,theta)

    center=tuple(Q(x) for row in packet["phase_center"] for x in row)
    assert len(center)==12 and Q(packet["phase_radius"])==Q(".046")
    caps=[]
    for m in (1,2):
        mass=angular_row_mass(R,resolution[3],m)
        probe=make_rank_probe(R,resolution[3],m,mass,edges)
        caps.extend((probe.alpha,)*3)
    assert Q(packet["reserve"])==Q(".00107")
    cap=Q(9,5)
    verify_quadratic_cap()
    verify_curvature(R0,R,cap,1024)
    # The .000699 left reserve on this first box is the independent
    # clipped .892 comparison already checked in the complete top proof.
    for radius,left,reserve in (
        (Q(".044"),Q(0),Q(".00247")), (Q(".046"),Q(".000699"),Q(".00107")),
    ):
        intervals=tuple((a-radius,a+radius) for a in center)
        upper=intercept+outside+outside_phase(phase,(*caps,*(Q(1),)*6),intervals)
        assert upper<-reserve
        surplus=verify_scaled_chord(R0,R,left,reserve,cap)
        print("full radial low box, phase half-width",radius,".920 gain upper",
              float(upper),"scaled chord surplus",float(surplus),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case",choices=("central","low"))
    args=parser.parse_args()
    if args.case in (None,"central"):
        replay_central()
    if args.case in (None,"low"):
        replay_low()


if __name__=="__main__":
    main()
