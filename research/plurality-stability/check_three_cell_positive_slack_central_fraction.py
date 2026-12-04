"""Directed PT5 positive-slack extraction on central mass triples."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import json

import check_three_cell_positive_slack_extraction as base
from check_three_cell_cubic_tilt_comparison import rescale_source

FRACTION = Fraction(23, 25)
WIDTH = Fraction(1, 5)
COEFFICIENTS = tuple(map(Fraction, (
    "1", "1.67", "2.73", "4.49", "7.53", "12.89", "22.46",
    "39.74", "71.2", "128.9", "235.4", "433.1", "801.8",
)))

certify = rescale_source(base.certify, "<central PT5 simplex domain>", {
    "if center_margin>0 and edge_slope>0 and edge_curvature>0:":
        "if center_margin>0:",
    "if 3*t0+2*y0>1:": "if 3*t0+2*y0>1 or y0>WIDTH-Fraction(1,6)+t1/2:",
    "y1=min(y1,(1-3*t0)/2)": "y1=min(y1,(1-3*t0)/2,WIDTH-Fraction(1,6)+t1/2)",
    "initial=(Fraction(0),Fraction(1,3),Fraction(0),Fraction(1,2))":
        "initial=(Fraction(1,3)-WIDTH,Fraction(1,3),Fraction(0),WIDTH)",
})
certify.__globals__.update(WIDTH=WIDTH, COEFFICIENTS=COEFFICIENTS)
theta = rescale_source(base.theta, "<central PT5 positive coefficient>", {})
theta.__globals__.update(FRACTION=FRACTION, COEFFICIENTS=COEFFICIENTS)


def degree_check(degree):
    return certify(degree)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    factor, panels, tail = theta()
    # Degree zero is already replayed in the global extraction. Its
    # edge-free restricted copy gives an independent check here.
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        tests = list(pool.map(degree_check, range(len(COEFFICIENTS)+1)))
    print(json.dumps({"fraction":factor,"width":str(WIDTH),"angular_panels":panels,
                      "tail":tail,"coefficients":list(map(str,COEFFICIENTS)),"tests":tests}))


if __name__=="__main__":
    main()
