"""Verify the comparison of the exact stage-66 and stage-74 modal coordinates."""

from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_stage74_wide_angular as stage74

stage66 = stage74.prior.c
raw = stage74.prior
STAGE74_SHA256 = "880357136a082b0318260cdaeed93205b59907183eac0321705705d077166112"


def read_states():
    data = stage66.RECEIPT.read_bytes()
    if sha256(data).hexdigest() != raw.BASE_SHA256:
        raise ValueError("Changed stage-66 fixture")
    older = json.loads(lzma.decompress(data))
    if (older["source_sha256"] != stage66.proof_pins()
            or older["scope"] != raw.SCOPE[:5]):
        raise ValueError("Changed scope or proof dependencies for stage 66")
    if sha256(stage74.RECEIPT.read_bytes()).hexdigest() != STAGE74_SHA256:
        raise ValueError("Changed stage-74 fixture")
    newer, _ = stage74.read_receipt()
    return older["stage"], newer


def inner(first, second, tt, uu, ww):
    """Inner product after projection off the ordinary balance direction."""
    p, q = first.coeffs(), second.coeffs()
    return (sum(c * tt[n] for n, c in enumerate((first * second).coeffs()))
            - sum(c * uu[n] for n, c in enumerate(p))
            * sum(c * uu[n] for n, c in enumerate(q)) / ww)


def main():
    ctx.prec = 128
    older, newer = read_states()
    with patch.object(stage66.mode.signed, "RESERVE", Q(0)):
        _, (phi66, _), _, _ = stage66.mode.metric(older)
    with patch.object(stage66, "F1", stage74.FIRST):
        (ex, sq, _, delta, raw_cost, g74, _, phi74, _, growth,
         C, floor, *_) = stage74.prepare(newer)
    if not raw_cost + C * sq(ex(stage74.AMPLITUDE[0])) * ex(stage74.CEILING) < floor:
        raise ValueError("The charged first-tilt shape can become negative")
    if not growth < delta * sq(ex(Q(41, 100))):
        raise ValueError("The stage-74 residual-norm bound failed")

    P = stage66.mode.proof
    tt = list(map(P.a_row, newer["spectrum"]["tt"]))
    uu = list(map(P.a_row, newer["spectrum"]["uu"]))
    ww = P.a_row(newer["spectrum"]["ww"])
    difference = phi66 - phi74
    norm = inner(difference, difference, tt, uu, ww)
    cross = 1 + inner(difference, g74, tt, uu, ww)
    if not (norm > 0 and cross > 0):
        raise ValueError("Unexpected sign of the retained cross-moments")
    ratio = (cross + ex(Q(41, 100)) * norm.sqrt()).upper()
    if not ratio < ex(Q(997, 1000)):
        raise ValueError(f"Modal transport estimate fails: {ratio}")
    print("Modal coordinate transfer through A74=3/40:",
          "squared difference", norm, "cross", cross,
          "A66/A74 <=", ratio, flush=True)


if __name__ == "__main__":
    main()
