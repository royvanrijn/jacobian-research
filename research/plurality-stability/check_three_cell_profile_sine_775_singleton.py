"""Replay the exact coupled-floor comparison at correlation 31/40."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import lzma

from flint import ctx

import check_three_cell_profile_sine_coupled_interval as proof

RECEIPT = Path(__file__).with_name("three_cell_profile_sine_775_singleton_verification.json.xz")


def proof_pins():
    path = Path(__file__)
    return proof.proof_pins() | {path.name: sha256(path.read_bytes()).hexdigest()}


def main():
    data = json.loads(lzma.decompress(RECEIPT.read_bytes()))
    if data["source_sha256"] != proof_pins():
        raise ValueError("Pinned proof files changed")
    record = data["record"]
    if tuple(map(Fraction, record["comparison"]["rho"])) != (Fraction(31, 40),) * 2:
        raise ValueError("Expected the rate 31/40 at both interval endpoints")
    ctx.prec = 128
    checked = proof.floor.certify_pointwise()
    proof.floor.certify_gains()
    proof.interval.polynomial.polynomial.main()
    result = proof.replay_slab(record)
    print(json.dumps({"triangle_boxes": checked, "singleton": "31/40", "result": result}, indent=2))


if __name__ == "__main__":
    main()
