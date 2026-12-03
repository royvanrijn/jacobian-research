"""Check the signed simultaneous extraction of the first two cosine powers."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json

import check_three_cell_ellipsoidal_phase_tilts as ellipsoid
import check_three_cell_positive_slack_extraction as positive


RATIO = Fraction(6,5)
RECEIPT = Path(__file__).with_name("three_cell_signed_positive_extraction_verification.json")
SHAPE_VERIFIER = ellipsoid.base.rescale(positive.certify, "<signed cosine extraction>", {
    "terms=[(1,arb(2)),(2,-arb(1)/2)]": "terms=[(1,exact(RATIO)),(2,-arb(1)/2)]",
    "poly=arb_poly([arb(1)/2,arb(2),-arb(1)])": "poly=arb_poly([arb(1)/2,exact(RATIO),-arb(1)])",
    "if degree==1:\n        return degree,None,0\n    ": "",
    "coeff=COEFFICIENTS[degree-1]": "coeff=0",
    "for n in range(k,degree+1,2))": "for n in range(k,degree+1,2) if n>=3)",
    "powers=[exact(comb(degree,j)) for j in range(degree+1)]": (
        "powers=[exact(comb(degree,j)) if j>=3 else arb(0) for j in range(degree+1)]"
    ),
    "for j in range(0,degree+1,2)))": "for j in range(4,degree+1,2)))",
})
SHAPE_VERIFIER.__globals__["RATIO"] = RATIO


def verify_shapes():
    degrees = (0, *range(3,10))
    shapes = [SHAPE_VERIFIER(j) for j in degrees]
    coefficients = positive.COEFFICIENTS
    for degree in range(10,14):
        required = degree+RATIO*degree*(degree-1)/2
        if coefficients[degree-1] < required:
            raise ValueError(f"Insufficient positive slack coefficient at {degree}")
    tail = coefficients[-1]/(13*12)-2
    if tail < Fraction(1,13)+RATIO/2:
        raise ValueError("Insufficient positive curvature in the infinite tail")
    source = Path(positive.__file__)
    return dict(
        first_power_ratio=str(RATIO),
        high_shifted_power_coefficient=str(tail),
        shapes=[dict(degree=j, vertex_radius=radius, boxes=count)
                for j,radius,count in shapes],
        base_checker_sha256=sha256(source.read_bytes()).hexdigest(),
    )


def main():
    parser = ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--verify", action="store_true")
    action.add_argument("--write-receipt", action="store_true")
    args = parser.parse_args()
    result = verify_shapes()
    if args.write_receipt:
        RECEIPT.write_text(json.dumps(result, indent=2)+"\n")
    elif result != json.loads(RECEIPT.read_text()):
        raise ValueError("Signed positive slack replay differs from the retained receipt")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
