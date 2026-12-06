"""Verify a joint angular support with the two finite-row spectral observations."""
import json
from fractions import Fraction as Q
from pathlib import Path

from flint import ctx
from check_three_cell_d900_joint_observer_support import ObserverSupport
from check_three_cell_d900_positive_ray_high_0920 import load_xz
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_signed_angular_gamma_split import amplitude


SOURCE=Path(__file__).resolve().parent


def step_feature(record,edges,widths,mode):
    """Mean or centered observation of a deterministic step law."""
    r,m,N=Q(record["rate"]),record["harmonic"],record["order"]
    mass=amplitude(r,m,N)[0]
    total=sum(mass)
    coeff=[a/total.sqrt() for a in mass]
    if mode>=0:
        stock=tuple(enclose(Q(a,record["direction_den"])) for a in record["direction"][mode])
        shift=sum(a*b.sqrt() for a,b in zip(stock,mass,strict=True))/total
        coeff=[a*b.sqrt()-shift*b for a,b in zip(stock,mass,strict=True)]
    tau=[-enclose(e).log()/enclose(1-r*r) for e in edges[:-1]]
    center=enclose(Q(m,3)).sin_pi()
    sine=[(m*enclose(p)).sin_pi()-center for p in widths]
    result=enclose(0)
    for j,c in enumerate(coeff):
        shape=enclose(1+Q(m,2)+j)
        norm=shape.gamma()
        vals=[x.gamma_upper(shape)/norm for x in tau]+[enclose(0)]
        result+=c*sum((a-b)*z for a,b,z in zip(vals[:-1],vals[1:],sine,strict=True))
    return result


def main():
    ctx.prec=420
    sample=json.loads((SOURCE/"three_cell_signed_angular_joint_support_0920.json").read_text())
    records=[row for row in json.loads((SOURCE/"three_cell_signed_angular_gamma_split.json").read_text())["records"]
             if Q(row["rate"])==Q(".92")]
    assert [r["harmonic"] for r in records]==[1,2]
    price=load_xz("three_cell_d900_positive_ray_high_0920.json.xz")["prices"][0]
    v=tuple(map(Q,sample["v"]))
    assert v==(Q(-1),Q(1),Q(1,4),Q(-1,4))
    edges=tuple(map(Q,sample["edges"]))
    assert edges[0]==1 and edges[-1]==0 and all(a>b for a,b in zip(edges,edges[1:]))
    law1,law2=[tuple(map(Q,row)) for row in sample["laws"]]
    for law in (law1,law2):
        assert all(0<=p<=1 for p in law)
        assert sum((a-b)*p for a,b,p in zip(edges[:-1],edges[1:],law,strict=True))==Q(1,3)
    hybrid=tuple(step_feature(records[m-1],edges,law,mode)
                 for m,mode,law in ((1,-1,law1),(2,-1,law2),(1,0,law1),(2,0,law2)))
    engine=ObserverSupport(sample["width_order"],sample["radial_order"],186,(),price,
                           spectral=[(rec,0,0) for rec in records])
    full=[Q(0)]*16
    full[4],full[7]=v[:2]
    upper=engine.upper((*full,*v[2:]),(Q(sample["xi"]),Q(0),Q(0)))
    lower=sum(enclose(a)*b for a,b in zip(v,hybrid,strict=True)).lower()
    assert upper<enclose(Q(sample["upper"]))<enclose(Q(sample["hybrid_lower"]))<lower
    print("joint support upper",float(upper),"separately attained hybrid lower",float(lower),
          "directed gap",float(lower-upper),flush=True)


if __name__=="__main__":
    main()
