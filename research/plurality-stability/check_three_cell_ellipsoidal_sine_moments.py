"""Directed residual ellipsoid with joint sine-moment gain certificates."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

from flint import arb

import check_three_cell_ellipsoidal_parabolic_first as parabolic
import check_three_cell_first_sine_moments as moments


base = parabolic.base
RECEIPT = Path(__file__).with_name("three_cell_ellipsoidal_sine_moments_verification.json.xz")
PARABOLIC_GAIN = parabolic.parabolic_first_gain


def first_gain(stage):
    raw = arb(stage["mu_raw_profile_upper"]).upper()
    mean = arb(stage["mu_mean_upper"]).upper()
    best = PARABOLIC_GAIN(stage)
    for raw_cap, mean_cap, gain in moments.CLAIMS:
        if raw <= base.enclose(Fraction(raw_cap)) and mean <= base.enclose(Fraction(mean_cap)):
            best = max(best, base.enclose(Fraction(gain)).lower())
    return best


def certify_slab(left, right, declared_stages=None, declared_fields=None):
    with patch.object(parabolic, "parabolic_first_gain", first_gain):
        return parabolic.certify_slab(left, right, declared_stages, declared_fields)


def pins():
    paths = (Path(__file__), Path(moments.__file__), moments.RECEIPT)
    return parabolic.pins() | {path.name: sha256(path.read_bytes()).hexdigest() for path in paths}


def replay_one(record):
    left,right=map(Fraction,record["rho"])
    check=certify_slab(left,right,record["stages"],record["ellipsoid_fields"])
    if check!=record:
        raise ValueError("The sine-moment comparison replay differs from the retained receipt")
    return check


verify=base.rescale(base.verify,"<ellipsoidal sine moments verify>",{})
verify.__globals__.update(pins=pins,replay_one=replay_one)
main=base.rescale(base.main,"<ellipsoidal sine moments command>",{})
main.__globals__.update(RECEIPT=RECEIPT,certify_slab=certify_slab,verify=verify,pins=pins)


if __name__=="__main__":
    main()
