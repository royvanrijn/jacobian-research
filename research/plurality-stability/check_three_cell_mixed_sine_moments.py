"""Directed sine gains with exact one-coordinate moments and cross-label products."""

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path
import argparse
import json

from flint import arb

import check_three_cell_ellipsoidal_phase_tilts as ellipsoid
import check_three_cell_first_sine_moments as sine


def concave_sine_ratio(x, pi):
    if x <= arb(1)/2:
        return (pi*x).sin()/x
    if x >= arb(1)/2:
        return 4*(1-x)
    raise ValueError("An exact rational argument must determine its half-interval")


def secant_lower(a, y, pi):
    value = ((pi*a).sin()-pi*a*(pi*a).cos())/a**2
    if y > a:
        value = (concave_sine_ratio(a,pi)-concave_sine_ratio(y,pi))/(y-a)
    return value.lower()



certify=ellipsoid.base.rescale(sine.certify,"<mixed sine moment cover>",{
    "        for v in (m0,m1,m2):\n            lo,hi=v.lower(),v.upper()": (
        "        for v,others in zip((m0,m1,m2),(m1*m2,m0*m2,m0*m1),strict=True):\n"
        "            lo,hi=v.lower(),v.upper()"),
    "            data.append((s,b,c.lower(),excess,(c_upper/4).upper()))": (
        "            a_lower=min(lo,(1-hi).lower())\n"
        "            a_upper=min(arb(1)/2,hi,(1-lo).upper())\n"
        "            data.append((s,b,c.lower(),excess,(c_upper/4).upper(),\n"
        "                         (2*others).upper(),a_lower,a_upper))"),
    "        for (s,b,c,excess,cap),e in zip(data,(e0,e1,e2),strict=True):": (
        "        for (s,b,c,excess,cap,cross,a_min,a_max),e in zip(data,(e0,e1,e2),strict=True):"),
    "            if vlo>0:\n                hi=min(hi,(cap/vlo).upper())": (
        "            if vlo>0:\n"
        "                hi=min(hi,(cap/vlo).upper())\n"
        "                lo=max(lo,((1-cross/vlo)/2).lower())\n"
        "            if 1-2*hi>0:\n"
        "                vhi=min(vhi,(cross/(1-2*hi)).upper())\n"
        "                if vlo>vhi:\n"
        "                    return True\n"
        "            y=min(arb(1),(a_min+vlo*lo/a_max).lower())\n"
        "            if a_min>0:\n"
        "                b=max(b,secant_lower(a_min,y,pi))"),
})
certify.__globals__["secant_lower"] = secant_lower


RECEIPT = Path(__file__).with_name("three_cell_mixed_sine_moments_verification.json")
CLAIMS = (
    (".50", ".24", "1.035"),
    (".42", ".22", "1.05"),
    (".40", ".20", "1.07"),
    (".318", ".172", "1.10"),
    (".286", ".163", "1.115"),
    (".272", ".158", "1.12"),
    (".264", ".154", "1.17"),
    (".252", ".150", "1.265"),
    (".245", ".144", "1.35"),
    (".241", ".142", "1.37"),
    (".235", ".140", "1.42"),
    (".220", ".138", "1.50"),
    (".207", ".132", "1.61"),
    (".195", ".125", "1.71"),
    (".186", ".123", "1.77"),
    (".176", ".117", "1.85"),
    (".163", ".111", "1.94"),
    (".152", ".103", "2.04"),
    (".137", ".100", "2.10"),
    (".117", ".092", "2.22"),
    (".094", ".077", "2.30"),
    (".080", ".072", "2.38"),
)


def replay_claim(claim):
    raw, mean, gain = map(Fraction, claim)
    boxes = certify(raw, mean, gain)
    return dict(raw=str(raw), mean=str(mean), gain=str(gain), boxes=boxes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--probe", nargs=3)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write-receipt", action="store_true")
    parser.add_argument("--workers", type=int, default=1)
    args=parser.parse_args()
    if args.probe:
        print(replay_claim(args.probe))
        return
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        records = list(pool.map(replay_claim, CLAIMS))
    if args.write_receipt:
        RECEIPT.write_text(json.dumps(records,indent=2)+"\n")
    elif records != json.loads(RECEIPT.read_text()):
        raise ValueError("The coupled sine gains differ from the retained receipt")
    print(json.dumps(records))


if __name__ == "__main__":
    main()
