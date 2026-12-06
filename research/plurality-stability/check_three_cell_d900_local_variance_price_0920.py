
"""Replay the .920 fixed price with a localized angular variance tangent."""
import argparse
from fractions import Fraction as Q
import json
import lzma
from pathlib import Path

from flint import arb, ctx
from check_three_cell_d900_angular_variance_0920 import replay_price
from check_three_cell_d900_central_recentered_price_0920 import ellipsoid_upper
from check_three_cell_d900_joint_moment_0920 import R, complete, directions
from check_three_cell_local_angular_variance import PANELS, verify_case
from check_three_cell_radial_angular_price_secants import certify_price
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord
from check_three_cell_sharp_angular_diagonal import sharp_rows
from check_three_cell_signed_angular_gamma_split import amplitude

SOURCE = Path(__file__).resolve().parent
TAU = Q(".824")
SCALE = 2**24


def refined_price(price, law, probe):
    n = probe["subdivisions"]
    old = tuple(map(Q, price["edges"]))
    assert old == tuple(map(Q, law["edges"]))
    assert n == 4 and tuple(probe["panels"]) == PANELS
    edges = tuple(a+(b-a)*Q(k,n) for a,b in zip(old[:-1],old[1:],strict=True) for k in range(n))+(Q(0),)
    refined_probes = [[row for row in rows for _ in range(n)] for rows in price["price"]["probes"]]
    refined = dict(price, edges=list(map(str,edges)),
                   template=[row for row in price["template"] for _ in range(n)],
                   price=dict(price["price"], probes=refined_probes))

    columns,_ = amplitude(R,1,price["diagonal_order"])
    d = enclose(1-R*R)
    args = tuple(-enclose(x).log()/d for x in edges[:-1])
    weights = [arb(0)]*(len(edges)-1)
    start, end = n*min(PANELS), n*(max(PANELS)+1)
    for j,c in enumerate(columns):
        shape = arb(3)/2+j
        tail = [x.gamma_upper(shape,1) for x in args[start:end+1]]
        for k,(a,b) in enumerate(zip(tail[:-1],tail[1:],strict=True),start):
            weights[k] += c*(a-b)
    values = tuple(tuple(enclose(Q(x,SCALE)) for x in row) for row in probe["probe"])
    assert len(values)==len(weights) and all(len(row)==3 for row in values)

    shift = [(arb(0),)*3 for _ in weights]
    offset = arb(0)
    for k in PANELS:
        lo,hi = n*k,n*(k+1)
        mass = sum(weights[lo:hi])
        assert mass>0
        center = tuple(sum(w*a[i] for w,a in zip(weights[lo:hi],values[lo:hi],strict=True))/mass
                       for i in range(3))
        for j in range(lo,hi):
            u = tuple(a-b for a,b in zip(values[j],center,strict=True))
            offset += enclose(TAU)*weights[j]*sum(v*v for v in u)
            shift[j] = tuple(-2*enclose(TAU)*v for v in u)
    return refined, (shift,offset)


def replay(packet, audit_old=False):
    ctx.prec = 500
    p = packet["price"]
    assert R == Q(p["rate"]) == Q(".920")
    assert Q(p["alpha"]) == 1-R**2
    assert p["diagonal_order"] == p["resolution"][3] == 186
    law = json.loads((SOURCE/"three_cell_d900_central_template_hull_0920.json").read_text())["panel_averaged_law"]
    verify_case(law,R,1,TAU,PANELS,Q(".0464"))
    refined, correction = refined_price(p,law,packet["probe"])
    print("Fixed local offset",float(correction[1].upper()),flush=True)
    if audit_old:
        replay_price(dict(p,intercept=packet["old_intercept"]))
    edges = tuple(map(Q,refined["edges"]))
    g = tuple(tuple(map(Q,row)) for row in refined["template"])
    assert all(len(row)==3 and sum(row)==0 for row in g)
    masses = tuple(a-b for a,b in zip(edges[:-1],edges[1:],strict=True))
    assert all(sum(a*b for a,b in zip(masses,col,strict=True))==0
               for col in zip(*g,strict=True))
    theta = tuple(tuple(map(Q,row)) for row in p["theta"])
    schedule = ((Q(0),Q(p["c"])),)
    probes = directions()
    ctx.prec = 780
    complete_radial = complete(R,probes,sharp_rows(R,True),refined["price"],theta,
                               schedule,edges,g,Q(p["tail"]))
    args = (R,R,edges,0,refined["price"],schedule,Q(1),True,True,
            (Q(1),probes),tuple(p["resolution"]))
    _,bound = certify_price(args, radial_residual=complete_radial,
                            angular_gap=(1-R**2,tuple(tuple(row) for row in p["phase_price"])),
                            angular_panel_shift=correction)
    assert bound<=Q(packet["intercept"])
    center = tuple(map(Q,packet["center"]))
    radius = Q(packet["radius"])
    multiplier = Q(packet["normal_multiplier"])
    assert radius==Q(".031")
    corrected = dict(p,intercept=packet["intercept"])
    old = dict(p,intercept=packet["old_intercept"])
    upper,T,_,weights,*_ = ellipsoid_upper(corrected,center,radius,multiplier)
    with lzma.open(SOURCE/"three_cell_d900_central_recentered_price_0920.json.xz","rt") as source:
        larger = json.load(source)["refined"]
    other_center = tuple(map(Q,larger["center"]))
    displacement = tuple(sum(a*(b-c) for a,b,c in zip(row,center,other_center,strict=True)) for row in T)
    squared = sum(w*u*u for w,u in zip(weights,displacement,strict=True))
    assert squared < (Q(larger["radius"])-radius)**2
    old_upper,*_ = ellipsoid_upper(old,center,Q(".035"),multiplier)
    reserve = Q(".00023")
    assert upper<enclose(Q("-.00027"))<-enclose(reserve)
    margin = verify_d900_piecewise_chord(Q(".0006994055"),reserve)
    print("Corrected intercept",float(bound),"old upper at .035",float(old_upper.upper()),
          "new upper at .031",float(upper.upper()),"chord surplus",float(margin),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit-old",action="store_true")
    args = parser.parse_args()
    with lzma.open(SOURCE/"three_cell_d900_local_variance_price_0920.json.xz","rt") as file:
        packet = json.load(file)
    replay(packet,args.audit_old)


if __name__=="__main__":
    main()
