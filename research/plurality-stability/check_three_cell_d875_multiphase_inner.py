"""Directed comparison in the D875 inner annulus at correlation 881/1000."""
from fractions import Fraction as Q
import argparse
import json
from pathlib import Path

from flint import ctx

import check_three_cell_radial_angular_price_inner as inner
from check_three_cell_radial_angular_d875_fourth import verify_radial
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_sharp_angular_diagonal import sharp_rows,WITNESSES


def verify_lower_regions(r,direction,probe_rate):
    from check_three_cell_radial_angular_d875_fourth import __file__ as source
    records=json.loads(Path(source).with_name("three_cell_d875_seventh_angular_inner.json").read_text())

    row=sharp_rows(r,fine=True)
    total,finite,tau=map(Q,(".8741055",".8740461",".6627"))
    verify_radial(row,r,direction,tau,finite,total)
    windows=(
        ("small", ".008", ".0105","1",680),
        ("middle",".0103",".012", "1",680),
        ("middle",".0117",".014", "1",680),
        ("middle",".0138",".016", ".94",750),
    )
    previous=Q(".008")
    rate=enclose(r)
    for record,lower,upper,knob,density in windows:
        lo,hi,k=map(Q,(lower,upper,knob))
        assert lo<=previous<hi
        inner.load_case(r,r,dict(records[record],c=str(total),tau=str(tau)),
                        probe=(direction,probe_rate),radial_row=row,signed_remainder=True)
        s=enclose(k)
        value=inner.run_test(rate,rate,enclose(k*hi),density,enclose(k*lo))
        upper_gain=inner.TAU-s*inner.GAMMA+s*s*(value+inner.GAMMA-inner.TAU)
        assert upper_gain<-enclose(Q(".015")),(lo,hi,upper_gain)
        previous=hi
    assert previous==Q(".016")
    print("relative upper below -0.015 at",r,"on",Q(".008"),previous,flush=True)

    for lower,upper,c,head in (
        (".8803", ".88065",".869422", ".8693648"),
        (".88065",".881",  ".8710984",".8710389"),
    ):
        left,right,total,finite=map(Q,(lower,upper,c,head))
        tau=Q(".68")
        row=sharp_rows(left,fine=True)
        verify_radial(row,right,direction,tau,finite,total)
        inner.load_case(left,right,dict(records["second_band"],c=c,tau=str(tau)),
                        probe=(direction,probe_rate),radial_row=row,signed_remainder=True)
        mid=(left+right)/2
        for a,b in [(left,mid),(mid,right)]:
            upper=inner.run_test(enclose(a),enclose(b),enclose(Q(".008")),620)
            assert upper<-enclose(Q(".026")),(a,b,upper)
    print("relative upper below -0.026 on .8803--.881 and |beta|<=.008",flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full",action="store_true",help="also replay the lower moment regions")
    args=parser.parse_args()
    ctx.prec=384
    r,probe_rate=Q(".881"),Q(".875")
    point,=[entry for entry in json.loads(WITNESSES.read_text())["point_rank_one"]
            if Q(entry["rate"])==probe_rate]
    direction=tuple(point["direction"])
    data=Path(__file__).with_name("three_cell_d875_multiphase_inner_0881.json")
    witness=json.loads(data.read_text())
    row=sharp_rows(r,fine=True)
    total,finite,tau=map(Q,(".8764590",".8763985",".657"))
    assert Q(witness["c"])==total and Q(witness["tau"])==tau
    verify_radial(row,r,direction,tau,finite,total)
    inner.configure_width_grid(420,Q(7,200),diagonal_degrees=56)
    inner.load_case(r,r,witness,probe=(direction,probe_rate),radial_row=row,signed_remainder=True)
    lo,hi=Q(".016"),Q(".020")
    upper=inner.run_test(enclose(r),enclose(r),enclose(hi),1050,enclose(lo))
    assert upper < -enclose(Q(".0013")),upper
    print("relative upper",float(upper),"at",r,"on",lo,hi,flush=True)
    if args.full:
        verify_lower_regions(r,direction,probe_rate)


if __name__=="__main__":
    main()
