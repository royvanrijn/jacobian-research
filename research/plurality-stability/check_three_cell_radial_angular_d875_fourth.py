"""Directed comparison on the fourth D875 slab, [.865,.870]."""

import argparse
import json
import lzma
from fractions import Fraction as Q
from pathlib import Path

from flint import arb, arb_mat, ctx

import check_three_cell_radial_angular_price_inner as inner
from check_three_cell_radial_angular_d875 import REFERENCE, INNER_RADIUS, OUTER_RADIUS, hybrid_row
from check_three_cell_radial_angular_prices import enclose, positive_pivots
from check_three_cell_radial_angular_probe_transition import probe_vector, verify_chord, verify_endpoint
from check_three_cell_sharp_angular_diagonal import WITNESSES, sharp_gram, sharp_rows


RECEIPT = Path(__file__).with_name("three_cell_radial_angular_d875_fourth.json.xz")
LOW, MID, HIGH = map(Q, (".865", ".8675", ".870"))
RIGHT_RADIUS = Q(".023")


def verify_radial(rows, rate, direction, tau, finite, total):
    gram, tail = sharp_gram(rows, rate, 48)
    vector = probe_vector(direction, 48, rate, REFERENCE)
    precision = arb_mat([[int(i == j) for j in range(48)] for i in range(48)])
    precision -= enclose(tau)*vector*vector.transpose()
    first = positive_pivots(precision)
    second = positive_pivots(enclose(finite)*precision.inv()-gram)
    assert enclose(finite)+tail < enclose(total) <= 1
    print("radial", rate, total, float(first), float(second), float(tail.upper()), flush=True)


def tilted_row(lower=LOW):
    cutoff, penalty = Q(18), Q(".06")
    for a,b,w,near in sharp_rows(lower, fine=True):
        if a >= cutoff:
            yield a,b,w,near
            continue
        endpoint = cutoff if b is None else min(b,cutoff)
        count = 1 if near else int(8*(endpoint-a))+1
        for j in range(count):
            x = a+(endpoint-a)*j/count
            y = a+(endpoint-a)*(j+1)/count
            coefficient = (w-enclose(penalty)*(arb(1) if near else enclose(y).sqrt())).lower()
            assert coefficient > 0
            yield x,y,coefficient,near
        if b is None or cutoff < b:
            yield cutoff,b,w,near


def angular_curvature(l, u):
    left,right = map(enclose,(l,u))
    rate = left.union(right)
    a,b,c = 3*rate,6*(rate+1/rate),4/rate
    v = 2*c+b
    disc = (v*v-4*c*(b+a)).sqrt()
    roots = ((v-disc)/(2*c),(v+disc)/(2*c))
    assert min(roots) > 0
    q_exp = max(a.upper(),*(abs((a-b*w+c*w*w)*(-w).exp()).upper() for w in roots))
    first = 2*arb.pi().sqrt()*q_exp
    second = max(
        ((1/left+3*right)*(arb(2)/arb(1).exp()).sqrt()).upper(),
        (4/left*(arb(3)/2)**(arb(3)/2)*(-arb(3)/2).exp()).upper(),
    )
    return ((first+second)/(1-right**2)**(arb(5)/2)).upper()


def check_curvature(direction):
    tau = Q(".5957")
    verify_radial(list(tilted_row()), HIGH, direction, tau, Q(".999978"), Q(1))
    tail = arb(2)/3*enclose(Q(18)).gamma_upper(arb(3)/2)
    weight = enclose(tau/Q(".06"))+tail/enclose(INNER_RADIUS**2)
    angular = max(angular_curvature(Q(j,10000),Q(j+1,10000)) for j in range(8650,8700))
    assert angular < enclose(Q("428.202"))
    assert angular*weight < 4252
    charge = enclose(Q(4252)*(MID-LOW)**2/2)
    assert MID-LOW == HIGH-MID
    assert charge < enclose(Q(".01329"))
    return charge


def verify_inner(records, direction):
    ctx.prec = 384
    charge = check_curvature(direction)
    assert enclose(Q(".022")) > charge
    inner.configure_width_grid(360, Q(1,25))

    settings = {
        "band": (LOW,HIGH,Q(".891")),
        "mid": (MID,MID,Q(".863")),
        "right": (HIGH,HIGH,Q(".882")),
    }
    settings_verified = set()

    def load(index, tag):
        a,b,c = settings[tag]
        tau = Q(".70")
        row = hybrid_row(a, Q(".20"))
        if tag not in settings_verified:
            verify_radial(row,b,direction,tau,c-Q(".0003"),c)
            settings_verified.add(tag)
        inner.load_case(a,b,dict(records[index],c=str(c),tau=str(tau)),
                        probe=(direction,REFERENCE),radial_row=row,signed_remainder=True)

    def verify_annuli(cases,rho,end,reserve):
        previous = INNER_RADIUS
        for index,tag,start,stop,price_scale,density in cases:
            a,b,k = map(Q,(start,stop,price_scale))
            assert a <= previous < b
            previous = b
            load(index,tag)
            p = enclose(rho)
            value = inner.run_test(p,p,enclose(k*b),density,enclose(k*a))
            kk = enclose(k)
            bound = inner.TAU-kk*inner.GAMMA+kk*kk*(value+inner.GAMMA-inner.TAU)
            assert bound < -enclose(reserve), (a,b,bound)
            print("inner",rho,a,b,bound.upper(),flush=True)
        assert previous == end

    load(0,"band")
    for i in range(865,870):
        a,b = map(enclose,(Q(i,1000),Q(i+1,1000)))
        assert inner.run_test(a,b,enclose(INNER_RADIUS),330) < -enclose(Q(".012"))

    verify_annuli([
        (0,"mid",".0092",".0115","1",330),
        (0,"mid",".011",".0145","1",330),
        (0,"mid",".014",".018","1",330),
        (1,"mid",".017",".021","1",330),
        (1,"mid",".020",".0235",".94",330),
        (1,"mid",".023",".025",".91",330),
    ],MID,OUTER_RADIUS,Q(".022"))
    verify_annuli([
        (0,"band",".0092",".0115","1",380),
        (0,"right",".0105",".0122","1",330),
        (0,"band",".012",".0155","1",330),
        (0,"band",".0148",".0165","1",380),
        (1,"band",".016",".018","1",380),
        (1,"band",".0175",".021","1",330),
        (1,"band",".020",".023",".94",330),
    ],HIGH,RIGHT_RADIUS,Q(".001"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    with lzma.open(RECEIPT, "rt") as source:
        data = json.load(source)
    point, = [rec for rec in json.loads(WITNESSES.read_text())["point_rank_one"]
              if Q(rec["rate"]) == REFERENCE]
    direction = tuple(point["direction"])
    caps = tuple(map(Q,point["caps"]))
    assert len(direction) == 48
    assert tuple(data["direction"]) == direction and tuple(map(Q,data["caps"])) == caps
    edges = tuple(map(Q,data["edges"]))
    assert edges[0] == 1 and edges[-1] == 0
    assert all(lo > hi for lo,hi in zip(edges,edges[1:]))
    ctx.prec = 384
    verify_endpoint(data,(HIGH,"875",OUTER_RADIUS,Q(".0000125")),edges,args.workers,
                    (REFERENCE,direction,caps),
                    extra_covers=((data["inner_cover"],RIGHT_RADIUS,Q(".0000059")),))
    verify_chord(LOW,HIGH,Q("3.53"),Q(".000016"),Q(".0000125"))
    verify_inner(data["phase"],direction)


if __name__ == "__main__":
    main()
