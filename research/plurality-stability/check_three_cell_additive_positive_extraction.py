"""Verify an additive positive slack beyond the first cosine extraction."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
from inspect import getsource
from math import comb, factorial
from pathlib import Path
import json

from flint import arb, arb_poly, ctx

import check_three_cell_ellipsoidal_phase_tilts as ellipsoid
import check_three_cell_positive_slack_extraction as positive
import check_three_cell_signed_positive_extraction as signed


MIX = Fraction(4,5)
AMOUNT = Fraction(3,10)
RECEIPT = Path(__file__).with_name("three_cell_additive_positive_extraction_verification.json")
exact = positive.exact


def harmonic_polynomial(coefficients):
    degree = len(coefficients)-1
    terms = [
        (k, sum(coefficients[j]*exact(Fraction(comb(j,(j-k)//2),2**(j-1)))
                for j in range(k,degree+1,2)))
        for k in range(1,degree+1)
    ]
    powers = coefficients.copy()
    powers[0] -= sum(coefficients[j]*exact(Fraction(comb(j,j//2),2**j))
                     for j in range(0,degree+1,2))
    return terms, arb_poly(powers)


SOURCE_HEAD = getsource(positive.certify).split("    m2=",1)[0]
check_shape = ellipsoid.base.rescale(positive.certify, "<additive positive slack shape>", {
    SOURCE_HEAD: (
        "def certify(coefficients):\n"
        "    ctx.prec = 96\n"
        "    pi = arb.pi()\n"
        "    degree = len(coefficients)-1\n"
        "    terms, poly = harmonic_polynomial(coefficients)\n"
    ),
})
check_shape.__globals__["harmonic_polynomial"] = harmonic_polynomial


INTERIOR_ROWS = (
    (Fraction(3,1000), Fraction(51,1000)),
    (Fraction(1,100), Fraction(17,100)),
    (Fraction(1,40), Fraction(21,50)),
    (Fraction(1,20), Fraction(41,50)),
    (Fraction(2,25), Fraction(5,4)),
)
check_interior = ellipsoid.base.rescale(check_shape, "<additive tilted variance shape>", {
    "def certify(coefficients):": "def certify(coefficients, minimum, penalty):",
    "    upper_tt=": "    P-=exact(penalty)\n    upper_tt=",
    "if center_margin>0 and edge_slope>0 and edge_curvature>0:": "if center_margin>0:",
    "        if t1<=eps and y1<=eps:\n            return True\n": "",
    "initial=(Fraction(0),": "initial=(minimum,",
})


def interior_rows():
    records = []
    for minimum, coefficient in INTERIOR_ROWS:
        _, _, boxes = check_interior([arb(0),exact(MIX),arb(1)], minimum, coefficient)
        radius = Fraction(3,2)*(Fraction(1,3)-2*minimum)**2
        records.append(dict(minimum=str(minimum), coefficient=str(coefficient),
                            raw_cutoff=str(radius), boxes=boxes))
    return records


def certify_parameter_panel(left, right):
    low = exact(left)
    high = exact(right)
    exponential = (-high).exp()
    if exponential*sum(exact(coefficient)*low**j/factorial(j+1)
                       for j,coefficient in enumerate(positive.COEFFICIENTS)) >= exact(
                           positive.FRACTION+AMOUNT*(MIX+signed.RATIO)*right
                       ):
        return 0
    weights = [arb(0)]+[exponential*low**(j-1)/factorial(j) for j in range(1,14)]
    polynomial = [sum(weights[j]*comb(j,k) for j in range(k,14)) for k in range(14)]
    polynomial[1] -= exact(positive.FRACTION+AMOUNT*right*MIX)
    polynomial[2] -= exact(AMOUNT*right)
    return check_shape(polynomial)[2]


def cover(initial):
    waiting = [initial]
    records = []
    while waiting:
        left, right = waiting.pop()
        try:
            boxes = certify_parameter_panel(left,right)
        except ValueError as exc:
            if right-left <= Fraction(1,3200):
                raise ValueError(f"Uncovered angular parameter panel {(left,right)}") from exc
            middle = (left+right)/2
            waiting.extend(((middle,right),(left,middle)))
        else:
            records.append(dict(left=str(left), right=str(right), boxes=boxes))
    return records


def replay(workers):
    ctx.prec = 96
    shape = check_shape([arb(0),exact(MIX),arb(1)])
    large_parameter = positive.COEFFICIENTS[-1]/(13*12)-2
    if 11*(large_parameter-AMOUNT*(MIX+signed.RATIO)) < positive.FRACTION:
        raise ValueError("Insufficient positive curvature in the infinite tail")
    bands = [(Fraction(j,4),Fraction(j+1,4)) for j in range(44)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        panels = [item for packet in pool.map(cover,bands) for item in packet]
    paths = (Path(positive.__file__), positive.RECEIPT, Path(signed.__file__), signed.RECEIPT)
    return dict(
        first_factor=str(positive.FRACTION), mix=str(MIX), amount=str(AMOUNT),
        large_parameter_coefficient=str(large_parameter), shape=shape[2], panels=panels,
        interior_rows=interior_rows(),
        pins={path.name: sha256(path.read_bytes()).hexdigest() for path in paths},
    )


def main():
    parser = ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--verify", action="store_true")
    action.add_argument("--write-receipt", action="store_true")
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    result = replay(args.workers)
    if args.write_receipt:
        RECEIPT.write_text(json.dumps(result, indent=2)+"\n")
    elif result != json.loads(RECEIPT.read_text()):
        raise ValueError("Additive positive extraction differs from the retained receipt")
    print(f"{len(result['panels'])} parameter panels, "
          f"{sum(panel['boxes'] for panel in result['panels'])} shape boxes")


if __name__ == "__main__":
    main()
