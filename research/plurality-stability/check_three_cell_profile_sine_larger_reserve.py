"""Replay both endpoint-relative reserves used by the two-anchor comparison."""
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack, contextmanager
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch
import json
import lzma

from flint import ctx

import check_three_cell_profile_sine_mean_cap as mean_cap

RECEIPT = Path(__file__).with_name("three_cell_profile_sine_larger_reserve_verification.json.xz")
RESERVE = Fraction(1, 500)
SCOPES = ((Fraction(77, 100), Fraction(3081, 4000)), (Fraction(31, 40),) * 2)


@contextmanager
def relative_reserve():
    """Lower the adverse threshold consistently in every spectral resolvent."""
    priced = mean_cap.coupled.interval.proof.phase.proof
    base = priced.base
    spent = base.cc10.proof.spent
    expression = f"arb({RESERVE.numerator})/{RESERVE.denominator}"
    spectral = base.rescale(spent.gain_bound, "<relative reserve spectral bootstrap>", {
        "reserve=arb(1)/100000": f"reserve={expression}",
    })
    probes = base.rescale(priced.ellipsoidal.ProbeBank.prepare, "<relative reserve clipping bank>", {
        "thr=2-tail-arb(1)/100000": f"thr=2-tail-({expression})",
    })
    joint = priced.parabolic.joint.JointFirstProbeBank
    first = base.rescale(joint.prepare, "<relative reserve first tilted mean bank>", {
        "threshold=2-tail-arb(1)/100000": f"threshold=2-tail-({expression})",
        "super().prepare(": "super(JointFirstProbeBank,self).prepare(",
    })
    mean = base.rescale(priced.TiltMeanBank.prepare, "<relative reserve tilted mean bank>", {
        "threshold = 2-tail-arb(1)/100000": f"threshold = 2-tail-({expression})",
        "super().prepare(": "ORIGINAL_BANK.prepare(self, ",
    })
    with ExitStack() as context:
        bindings = [
            (spent, "gain_bound", spectral),
            (priced.ellipsoidal.ProbeBank, "prepare", probes),
            (joint, "prepare", first),
            (priced.TiltMeanBank, "prepare", mean),
            (base.cc10, "NORM_CAP", 2-RESERVE),
            (priced.exact.shifted.angular, "angular_terminal", lambda *args, **kwargs: None),
        ]
        for module, name, value in bindings:
            context.enter_context(patch.object(module, name, value))
        yield


def proof_pins():
    path = Path(__file__)
    return mean_cap.proof_pins() | {path.name: sha256(path.read_bytes()).hexdigest()}


def replay_one(record):
    with relative_reserve():
        return mean_cap.replay_slab(record)


def main():
    data = json.loads(lzma.decompress(RECEIPT.read_bytes()))
    if data["source_sha256"] != proof_pins():
        raise ValueError("Pinned proof files changed")
    records = data["records"]
    intervals = tuple(tuple(map(Fraction, record["comparison"]["rho"])) for record in records)
    if intervals != SCOPES or Fraction(data["adverse_reserve"]) != RESERVE:
        raise ValueError("The fixed endpoint reserve and correlation scopes differ")
    ctx.prec = 128
    checked = mean_cap.floor.certify_pointwise()
    mean_cap.floor.certify_gains()
    mean_cap.coupled.interval.polynomial.polynomial.main()
    with ProcessPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(replay_one, records))
    print(json.dumps({"triangle_boxes": checked, "adverse_reserve": str(RESERVE),
                      "results": results}, indent=2))


if __name__ == "__main__":
    main()
