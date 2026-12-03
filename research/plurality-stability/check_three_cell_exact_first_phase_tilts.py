"""Directed shifted-phase comparison with the exact first-coefficient reserve."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

from flint import arb

import check_three_cell_joint_shifted_phase_tilts as shifted


base = shifted.base
RECEIPT = Path(__file__).with_name("three_cell_exact_first_phase_tilts_verification.json.xz")


def first_gain_bound(stage):
    """Combine the old positive and quartic alternatives and the unspent first phase."""
    raw = arb(stage["mu_raw_profile_upper"]).upper()
    mean = arb(stage["mu_mean_upper"]).upper()
    simplex = (arb(2)/3).sqrt()
    q = shifted.quartic_ratio(raw)
    if mean <= simplex/2:
        q = max(q,(arb(4)/3-2*simplex*mean+2*mean**2-3*raw).lower())
    reserve = (1-arb.pi()**2/16)*q*q/2
    return (max(stage["gain_lower"],q,arb(12)/25+q/25)+reserve).lower()


def round_gain(bound):
    if not bound.is_finite():
        raise ValueError("Nonfinite phase gain enclosure")
    denominator = base.cc10.GAIN_DENOMINATOR
    return Fraction(int((denominator*bound).lower().floor().unique_fmpz()),denominator)


CERTIFY = base.rescale(shifted.CERTIFY,"<exact first phase modal comparison>",{
    '        new_first=max(first_gain,cubic.rounded_gain(stage["gain_lower"]))': (
        '        first_bound=first_gain_bound(stage)\n'
        '        new_first=max(first_gain,cubic.rounded_gain(first_bound))'
    ),
    '[(first_gain,new_first,stage["gain_lower"])]': '[(first_gain,new_first,first_bound)]',
})
CERTIFY.__globals__["first_gain_bound"] = first_gain_bound


def certify_slab(left,right,declared_stages=None):
    with patch.object(shifted,"CERTIFY",CERTIFY), \
         patch.object(base.cubic,"rounded_gain",round_gain):
        return shifted.certify_slab(left,right,declared_stages)


def pins():
    path = Path(__file__)
    return shifted.pins() | {path.name:sha256(path.read_bytes()).hexdigest()}


def replay_one(record):
    left,right = map(Fraction,record["rho"])
    check = certify_slab(left,right,record["stages"])
    if check != record:
        raise ValueError("The exact first phase slab differs from the retained receipt")
    return check


verify = base.rescale(base.verify,"<exact first phase modal verify>",{})
verify.__globals__.update(pins=pins,replay_one=replay_one)
main = base.rescale(base.main,"<exact first phase modal command>",{})
main.__globals__.update(RECEIPT=RECEIPT,certify_slab=certify_slab,verify=verify,pins=pins)


if __name__=="__main__":
    main()
