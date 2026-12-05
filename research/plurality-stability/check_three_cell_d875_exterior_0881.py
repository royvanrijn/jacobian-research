"""Complete D875 interval join through .881 using the shared exterior replay."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
import sys

from flint import ctx

from check_three_cell_d875_exterior_08806 import (
    END as LEFT_RATE, REF, RIGHT_MARGIN as LEFT_MARGIN, verify_outer,
)
from check_three_cell_scaled_hermite_chord import (
    verify_curvature, verify_quadratic_cap, verify_scaled_chord,
)
from check_three_cell_sharp_angular_diagonal import WITNESSES


END = Q(".881")
RIGHT_MARGIN = Q(".000005")
RADIUS = Q(".0212")
INPUT = Path(__file__).with_name("three_cell_d875_exterior_0881.json.xz")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--full", action="store_true", help="also replay the .8806 anchor and inner seam")
    args = parser.parse_args()
    point, = [
        item for item in json.loads(WITNESSES.read_text())["point_rank_one"]
        if Q(item["rate"]) == REF
    ]
    direction = tuple(point["direction"])
    caps = tuple(map(Q, point["caps"]))
    verify_outer(args.workers, direction, caps, rate=END, input_file=INPUT,
                 radius=RADIUS, reserve=RIGHT_MARGIN, counts=(11, 535, 35))
    ctx.prec = 100
    verify_quadratic_cap()
    verify_curvature(LEFT_RATE, END)
    margin = verify_scaled_chord(LEFT_RATE, END, LEFT_MARGIN, RIGHT_MARGIN)
    print("strict exterior join through", END, "with surplus", margin, flush=True)
    next_rate = Q(".8825")
    forward_curvature = Q("1.04")
    verify_curvature(END, next_rate, forward_curvature)
    forward_margin = verify_scaled_chord(END, next_rate, RIGHT_MARGIN, Q(0), forward_curvature)
    print("conditional exterior chord to", next_rate, "with surplus", forward_margin)
    if args.full:
        for name, options in (
            ("check_three_cell_d875_exterior_08806.py", ["--workers", str(args.workers), "--full"]),
            ("check_three_cell_d875_seam_join.py", ["--workers", str(min(2, args.workers))]),
        ):
            subprocess.run([sys.executable, "-B", str(INPUT.with_name(name)), *options], check=True)
        print("unrestricted strict comparison through", END, flush=True)


if __name__ == "__main__":
    main()
