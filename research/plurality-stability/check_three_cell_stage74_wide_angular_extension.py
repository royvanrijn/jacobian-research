"""Verify the additional stage-74 amplitude strip using the fixed wide-cube penalty."""

from fractions import Fraction as Q
from hashlib import sha256
from unittest.mock import patch

from flint import ctx

import check_three_cell_stage74_wide_angular as stage74

AMPLITUDE = (Q(2, 25), Q(21, 250))
MARGIN = Q(1, 5000)
FIXTURE_SHA256 = "880357136a082b0318260cdaeed93205b59907183eac0321705705d077166112"

# Rows are the modal, balance, and raw prices, in raw-ratio interval order.
PRICES = tuple(tuple(map(Q, row.split())) for row in (
    "4771/10000 -1601/10000 -3",
    "4771/10000 -1601/10000 -3",
    "4771/10000 -1601/10000 -3",
    "4771/10000 -1601/10000 -3",
    "4771/10000 -1601/10000 -3",
    "4771/10000 -1601/10000 -3",
    "873/2500 -1133/10000 -4353/2500",
    "887/5000 -539/10000 -503/2500",
    "221/2000 -4/125 433/1250",
    "663/10000 -89/5000 843/1250",
    "319/5000 -173/10000 137/200",
    "319/5000 -9/500 137/200",
    "319/5000 -179/10000 137/200",
    "319/5000 -179/10000 137/200",
    "319/5000 -179/10000 137/200",
    "319/5000 -9/500 137/200",
))


def main():
    ctx.prec = 128
    if sha256(stage74.RECEIPT.read_bytes()).hexdigest() != FIXTURE_SHA256:
        raise ValueError("Changed stage-74 fixture")
    stage, old_rows = stage74.read_receipt()
    rows = [(*old[:2], *prices) for old, prices in zip(old_rows, PRICES, strict=True)]
    finer_index = 8
    if rows[finer_index][:2] != (Q(47, 50), Q(423, 400)):
        raise ValueError("Changed finer raw-ratio interval")
    with patch.object(stage74.prior.c, "F1", stage74.FIRST):
        data = stage74.prepare(stage)
    with (patch.object(stage74.prior.c, "angular_bonus", stage74.wide_angular),
          patch.object(stage74.prior, "MARGIN", MARGIN)):
        ordinary = stage74.prior.compare(
            data, *AMPLITUDE, 8000, rows[:finer_index] + rows[finer_index+1:])
        finer = stage74.prior.compare(
            data, *AMPLITUDE, 22000, rows[finer_index:finer_index+1])
    print("Fixed .788 stage74 wide-angular extension", *AMPLITUDE,
          "raw bins", len(rows), "directed minimum margin",
          min(ordinary, finer), flush=True)


if __name__ == "__main__":
    main()
