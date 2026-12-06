"""Verify the enlarged .920 central region for actual maximizer widths."""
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

ROOT = Path(__file__).resolve().parent
STRETCH = 96
RESERVE = Q(".00316")


def normalized_intervals(region):
    points = tuple(tuple(map(Q,u)) for u in region)
    assert points and all(len(u)==len(points[0]) for u in points)
    center = tuple(sum(col)/len(col) for col in zip(*points,strict=True))
    return tuple(tuple(m+STRETCH*(x-m) for x,m in zip(u,center,strict=True))
                 for u in points)


def main():
    record=json.loads((ROOT/"three_cell_d900_projected_perimeter_price_0920.json").read_text())
    reference=next(x for x in json.loads((ROOT/"three_cell_d900_angular_variance_0920.json").read_text())
                   if x["name"]=="width-law-neighborhood")
    law=json.loads((ROOT/"three_cell_d900_width_graph_obstruction_0920.json").read_text())
    assert Q(record["rate"])==R and uniform_perimeter_ceiling()<enclose(Q("1.44"))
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
                            variance_weights=variance_weights,perimeter_cost=lam*Q("1.44"))
    first,second=[normalized_intervals(reference[key]) for key in ("first","second")]
    phase=tuple(normalized_intervals([[lo],[hi]])
                for lo,hi in reference["phase_bounds"])
    assert len(phase)==3*len(phase_price)
    outside=enclose(affine(product(first,second),price,theta))
    for m,prices in enumerate(phase_price,1):
        mass=angular_row_mass(R,resolution[3],m)
        costs=sum(max(alpha*v[0]**2+Q(pr,SCALE)*v[0] for v in b)
                  for pr,b in zip(prices,phase[3*(m-1):3*m],strict=True))
        outside+=mass*enclose(costs)
    gain=enclose(directed)+outside
    assert gain < enclose(-RESERVE), gain
    assert min(a[0] for a in first)>Q(".0259")
    chord()
    debit=Q("7.5")*(R-R0)**2/2
    assert debit==Q(".00294") < RESERVE
    print("maximizer widths",STRETCH,"times the nominal joint neighborhood",
          ".920 gain upper",gain.upper().str(14),
          "chord reserve",float(RESERVE-debit),flush=True)


if __name__=="__main__":
    main()
