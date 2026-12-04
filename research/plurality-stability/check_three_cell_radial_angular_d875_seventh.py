"""Directed comparison on the seventh D875 slab, [.8775,.880]."""
import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

from flint import arb, ctx

import check_three_cell_radial_angular_price_inner as inner
from check_three_cell_radial_angular_d875_fourth import angular_curvature, tilted_row, verify_radial
from check_three_cell_radial_angular_d875_sixth import (
    RELATIVE_CUTOFF, RESERVE_TO_CUTOFF, RESERVE_TO_OUTER, SMALL, OUTER,
)
from check_three_cell_radial_angular_d875_seventh_outer import (
    RECEIPT as OUTER_RECEIPT, RESERVE as OUTER_RESERVE, read, verify_outer,
)
from check_three_cell_radial_angular_probe_transition import verify_chord
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_sharp_angular_diagonal import sharp_rows, WITNESSES

REF=Q(".875")
LEFT=Q(".8775")
RIGHT=Q(".880")
SWITCH=Q(".8785")
K=Q(5963)

def verify_relative(records,direction):
    ctx.prec=384
    cutoff,penalty,tau=Q(18),Q(".055"),Q(".6292")
    verify_radial(list(tilted_row(LEFT,cutoff,penalty)),RIGHT,direction,tau,Q(".999936"),Q(1))
    tail=arb(2)/3 * enclose(cutoff).gamma_upper(arb(3)/2)
    weight=enclose(tau/penalty)+tail/enclose(SMALL**2)
    angular=max(angular_curvature(Q(j,10000),Q(j+1,10000)) for j in range(8775,8800))
    assert angular*weight<enclose(K)
    charge=enclose(K*(RIGHT-LEFT)**2/2)

    inner.configure_width_grid(420,Q(7,200),diagonal_degrees=56)
    settings={
        "first_band":(LEFT,SWITCH,".8635",".66",".86344"),
        "second_band":(LEFT,RIGHT,".871",".68",".87094"),
        "point":(RIGHT,RIGHT,".86816",".6627",".868105"),
    }
    rows={key:sharp_rows(lo,fine=True) for key,(lo,_,_,_,_) in settings.items()}
    for key,(lo,hi,c,tau,finite) in settings.items():
        verify_radial(rows[key],hi,direction,Q(tau),Q(finite),Q(c))
    def load(record,tag):
        lo,hi,c,tau,_=settings[tag]
        inner.load_case(lo,hi,dict(records[record],c=c,tau=tau),probe=(direction,REF),
                        radial_row=rows[tag],signed_remainder=True)
    for j in range(1755,1760):
        name="first_band" if j<1757 else "second_band"
        load(name,name)
        a,b=map(enclose,(Q(j,2000),Q(j+1,2000)))
        assert inner.run_test(a,b,enclose(SMALL),620) < 0

    tests=(
        ("small", ".008",  ".0105","1",   680,".0515"),
        ("middle",".0103", ".012", "1",   680,".0464"),
        ("middle",".0117", ".014", "1",   680,".0442"),
        ("middle",".0138", ".016", ".94", 750,".0316"),
        ("large", ".0158", ".0175",".93", 740,".00019"),
        ("large", ".017",  ".0185",".94", 740,".00203"),
        ("large", ".018",  ".0192",".95", 800,".00322"),
        ("large", ".019",  ".020", ".98", 850,".00073"),
    )
    previous=SMALL
    for name,lo,hi,s,density,deficit in tests:
        a,b,k,reserve=map(Q,(lo,hi,s,deficit))
        assert a<=previous<b
        load(name,"point")
        rate,kk=enclose(RIGHT),enclose(k)
        value=inner.run_test(rate,rate,enclose(k*b),density,enclose(k*a))
        upper=inner.TAU-kk*inner.GAMMA+kk*kk*(value+inner.GAMMA-inner.TAU)
        assert upper < -enclose(reserve),(a,b,upper)
        lhs=RESERVE_TO_CUTOFF if b<=RELATIVE_CUTOFF else RESERVE_TO_OUTER
        assert (enclose(lhs).sqrt()+enclose(reserve).sqrt())**2 > charge
        print("inner",RIGHT,previous,b,upper.upper(),flush=True)
        previous=b
    assert previous==OUTER

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    point, = [rec for rec in json.loads(WITNESSES.read_text())["point_rank_one"]
              if Q(rec["rate"]) == REF]
    records = json.loads(Path(__file__).with_name("three_cell_d875_seventh_angular_inner.json").read_text())
    verify_outer(read(OUTER_RECEIPT),args.workers)
    verify_chord(LEFT,RIGHT,Q("3.98"),Q(".000010"),OUTER_RESERVE)
    verify_relative(records,tuple(point["direction"]))


if __name__ == "__main__":
    main()
