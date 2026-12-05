"""Replay the inner D875 comparison and continuous rate join through 1767/2000."""

import argparse
from fractions import Fraction as Q
from pathlib import Path

from check_three_cell_d875_exterior_0883 import RATE as LEFT, RESERVE as OLD_EXTERIOR_RESERVE
from check_three_cell_d875_inner_0883 import (
    INPUT as OLD_INPUT, RADIUS, verify_inner_join,
)


RIGHT = Q(1767, 2000)
LEFT_RESERVE = Q("4.19e-7")
INPUT = Path(__file__).with_name("three_cell_d875_inner_08835.json")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    verify_inner_join(LEFT, RIGHT, RADIUS, LEFT_RESERVE, INPUT, OLD_INPUT,
                      RADIUS, OLD_EXTERIOR_RESERVE, args.workers)


if __name__ == "__main__":
    main()
