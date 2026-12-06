"""Verify the .920 central region with a nonuniform radial diagonal."""
import argparse
import json
from dataclasses import replace
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

from flint import ctx

from check_three_cell_d900_joint_moment_0920 import R, affine, complete, directions
from check_three_cell_d900_joint_moment_band import R0, chord
from check_three_cell_d900_width_variance_price_0920 import replay, uniform_perimeter_ceiling
from check_three_cell_radial_angular_price_band import SCALE
from check_three_cell_radial_angular_price_secants import angular_row_mass, certify_price
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_sharp_angular_diagonal import sharp_rows
from check_three_cell_scaled_hermite_chord import (
    verify_curvature, verify_quadratic_cap, verify_scaled_chord,
)

ROOT = Path(__file__).resolve().parent
STRETCH = 96
RESERVE = Q(".00316")


def normalized_intervals(region,stretch):
    points = tuple(tuple(map(Q,u)) for u in region)
    assert points and all(len(u)==len(points[0]) for u in points)
    center = tuple(sum(col)/len(col) for col in zip(*points,strict=True))
    return tuple(tuple(m+stretch*(x-m) for x,m in zip(u,center,strict=True))
                 for u in points)


def price_intercept(record):
    law=json.loads((ROOT/"three_cell_d900_width_graph_obstruction_0920.json").read_text())
    assert Q(record["rate"])==R
    lam=Q(".0015")
    assert Q(record["lambda_price"])==lam
    weights,theta,eps=replay(lam,Q(".02"))
    edges=tuple(map(Q,record["edges"]))
    assert edges==tuple(map(Q,law["edges"]))
    assert edges[0]==1 and edges[-1]==0 and all(a>b for a,b in zip(edges,edges[1:]))
    masses=tuple(a-b for a,b in zip(edges,edges[1:]))
    template=tuple(tuple(map(Q,u)) for u in record["template"])
    assert template[-1]==(0,0,0) and all(len(u)==3 and sum(u)==0 for u in template)
    assert all(sum(a*b for a,b in zip(masses,col,strict=True))==0
               for col in zip(*template,strict=True))
    var_map=dict(weights)
    integrated=tuple(lam*var_map.get(j,Q(0)) for j in range(len(masses)))
    variance_weights=tuple(a/b for a,b in zip(integrated,masses,strict=True))
    price=record["price"]
    phase_price=tuple(tuple(x) for x in record["phase_price"])
    schedule=((Q(0),Q(".92")),)
    coeff=directions()
    ctx.prec=780
    base=complete(R,coeff,sharp_rows(R,True),price,theta,schedule,edges,template,
                  schedule[0][1]*eps)
    correction=(1-eps)*sum(w*sum(z*z for z in a)
                          for w,a in zip(integrated,template,strict=True))
    residual=replace(base,fixed_cost=base.fixed_cost-enclose(correction))
    resolution=tuple(record["resolution"])
    assert resolution==(540,840,198,186,18)
    args=(R,R,edges,0,price,schedule,Q(1),True,True,(Q(1),coeff),resolution)
    alpha=1-R*R
    _,directed=certify_price(args,radial_residual=residual,angular_gap=(alpha,phase_price),
                            variance_weights=variance_weights)

    return directed,theta,price,phase_price,resolution[3]


def price_gain(replayed,first,second,phase,constant=Q(0)):
    directed,theta,price,phase_price,order=replayed
    alpha=1-R*R
    assert len(phase)==3*len(phase_price)
    assert min(a[0] for a in first)>Q(".0259")
    outside=enclose(affine(product(first,second),price,theta))
    for m,prices in enumerate(phase_price,1):
        mass=angular_row_mass(R,order,m)
        costs=sum(max(alpha*v[0]**2+Q(pr,SCALE)*v[0] for v in b)
                  for pr,b in zip(prices,phase[3*(m-1):3*m],strict=True))
        outside+=mass*enclose(costs)
    return enclose(directed+constant)+outside


def phase_intervals(reference,stretch):
    return tuple(normalized_intervals([[lo],[hi]],stretch)
                 for lo,hi in reference["phase_bounds"])


def replay_stretch(reference):
    record=json.loads((ROOT/"three_cell_d900_projected_perimeter_price_0920.json").read_text())
    replayed=price_intercept(record)
    assert uniform_perimeter_ceiling()<enclose(Q("1.44"))

    def gain_bound(radial_stretch,phase_stretch,constant=Q(0)):
        first,second=[normalized_intervals(reference[key],radial_stretch)
                      for key in ("first","second")]
        return price_gain(replayed,first,second,phase_intervals(reference,phase_stretch),constant)

    gain=gain_bound(STRETCH,STRETCH,Q(".0015")*Q("1.44"))
    assert gain < enclose(-RESERVE), gain
    chord()
    debit=Q("7.5")*(R-R0)**2/2
    assert debit==Q(".00294") < RESERVE
    print("projected-perimeter price",STRETCH,"times the nominal joint neighborhood",
          ".920 gain upper",gain.upper().str(14),
          "chord reserve",float(RESERVE-debit),flush=True)

    verify_quadratic_cap()
    curvature=Q(9,5)
    verify_curvature(R0,R,curvature,1024)
    for radial,phase,reserve in (
        (143,143,Q(".0022")), (128,221,Q(".0022")),
        (96,378,Q(".0022")), (72,486,Q(".0022")),
        (144,144,Q(".002132")),
    ):
        gain=gain_bound(radial,phase)
        assert gain < enclose(-reserve), gain
        surplus=verify_scaled_chord(R0,R,Q(0),reserve,curvature)
        print("all balanced widths, radial and sine stretches",radial,phase,
              ".920 gain upper",gain.upper().str(14),
              "scaled chord surplus",float(surplus),flush=True)


def replay_central(reference):
    name="three_cell_d900_nonuniform_radial_schedule_central_0920.json"
    replayed=price_intercept(json.loads((ROOT/name).read_text()))
    first=tuple((a,b-a,-b) for a,b in product(map(Q,(".172",".201")),
                                               map(Q,(".166",".196"))))
    cap=Q(9,5)
    verify_quadratic_cap()
    verify_curvature(R0,R,cap,1024)
    for lower,stretch,reserve in (
        (".08",96,Q(".0022")), (".08",102,Q(".002132")),
        (".075",72,Q(".0022")), (".071",48,Q(".0022")),
        (".066",24,Q(".0022")), (".062",1,Q(".0022")),
    ):
        second=tuple((a,b-a,-b) for a,b in product(map(Q,("0",".19559")),
                                                   map(Q,(lower,".255"))))
        gain=price_gain(replayed,first,second,phase_intervals(reference,stretch))
        assert gain < enclose(-reserve), gain
        surplus=verify_scaled_chord(R0,R,Q(0),reserve,cap)
        print("central lower y2",lower,"sine stretch",stretch,
              ".920 gain upper",gain.upper().str(14),
              "scaled chord surplus",float(surplus),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case",choices=("stretch","central"))
    args=parser.parse_args()
    reference=next(x for x in json.loads(
        (ROOT/"three_cell_d900_angular_variance_0920.json").read_text())
        if x["name"]=="width-law-neighborhood")
    if args.case in (None,"stretch"):
        replay_stretch(reference)
    if args.case in (None,"central"):
        replay_central(reference)


if __name__=="__main__":
    main()
