"""Directed relative correlation chord for the D875 inner region."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from flint import arb,ctx

import check_three_cell_d875_endpoint_join as previous
import check_three_cell_radial_angular_price_inner as inner
from check_three_cell_radial_angular_d875_fourth import verify_radial
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_sharp_angular_diagonal import sharp_rows,WITNESSES


LEFT=Q(".8803")
RIGHT=Q(".881")
LEFT_RESERVE=Q(".00087")
RIGHT_RESERVE=Q(".0013")
NEAR=Q(".008")
FAR=Q(".020")


def verify_constants(direction):
    row=sharp_rows(Q(".88"),fine=True)
    total,finite,tau=map(Q,(".8724585",".8723988",".68"))
    verify_radial(row,RIGHT,direction,tau,finite,total)
    cutoff=Q(25,2)
    for left,right,coefficient,origin in row:
        if left>=cutoff:
            break
        panel_end=cutoff if right is None else min(right,cutoff)
        ratio=(arb(2).sqrt() if origin else enclose(2*panel_end).sqrt())/coefficient
        assert ratio < enclose(Q("5.468"))
    tail=(arb(2).sqrt()*enclose(cutoff).gamma_upper(enclose(Q(3,2)))*2/3)
    assert tail < enclose(Q(".000012902"))
    weighted=enclose(Q("5.468")*tau/(1-total)+Q(".000012902")/NEAR**2)
    pi=arb.pi()
    def phi(x):
        return (-arb(x)**2/2).exp()/(2*pi).sqrt()
    f1=phi(0)*(1+phi(1))
    y=((arb(5)-arb(17).sqrt())/2).sqrt(),((arb(5)+arb(17).sqrt())/2).sqrt()
    ycap=max((abs((2-v*v)*v)*phi(v)).upper() for v in y)
    f2=2*phi(1)+ycap*phi(0)+4*phi(1)*phi(arb(2).sqrt())
    angular=arb(3).sqrt()*(3*f1*enclose(RIGHT)+f2/enclose(LEFT)) \
                            / enclose(1-RIGHT**2)**enclose(Q(5,2))
    curvature=pi*angular*weighted
    assert curvature<14628
    reserve=(enclose(LEFT_RESERVE).sqrt()+enclose(RIGHT_RESERVE).sqrt())**2
    charge=enclose(Q(14628,2)*(RIGHT-LEFT)**2)
    assert reserve>charge
    print("relative curvature",float(curvature.upper()),
          "relative chord surplus",float((reserve-charge).lower()),flush=True)


def verify_left_reserve(direction):
    assert previous.INNER_END==LEFT
    source=Path(inner.__file__).with_name("three_cell_d875_seventh_angular_inner.json")
    if not source.exists():
        from check_three_cell_radial_angular_d875_fourth import __file__ as source
        source=Path(source).with_name("three_cell_d875_seventh_angular_inner.json")
    records=json.loads(source.read_text())
    row=sharp_rows(LEFT,fine=True)
    for total,finite,tau in previous.INNER_ROWS:
        verify_radial(row,LEFT,direction,tau,finite,total)
    inner.configure_width_grid(420,Q(7,200),diagonal_degrees=56)
    rate=enclose(LEFT)
    last=NEAR
    for record,lower,upper,knob,density in previous.WINDOWS:
        lo,hi,k=map(Q,(lower,upper,knob))
        assert lo<=last<hi
        total,_,tau=previous.INNER_ROWS[2 if lo>=Q(".01985") else 1 if lo>=Q(".0197") else 0]
        inner.load_case(LEFT,LEFT,dict(records[record],c=str(total),tau=str(tau)),
                        probe=(direction,Q(".875")),radial_row=row,signed_remainder=True)
        s=enclose(k)
        value=inner.run_test(rate,rate,enclose(k*hi),density,enclose(k*lo))
        bound=inner.TAU-s*inner.GAMMA+s*s*(value+inner.GAMMA-inner.TAU)
        assert bound < -enclose(LEFT_RESERVE),(lo,hi,bound)
        last=hi
    assert last==FAR
    print("all left annuli have relative reserve",LEFT_RESERVE,flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay-left",action="store_true")
    args=parser.parse_args()
    ctx.prec=384
    point,=[entry for entry in json.loads(WITNESSES.read_text())["point_rank_one"]
            if Q(entry["rate"])==Q(".875")]
    direction=tuple(point["direction"])
    verify_constants(direction)
    if args.replay_left:
        verify_left_reserve(direction)


if __name__=="__main__":
    main()
