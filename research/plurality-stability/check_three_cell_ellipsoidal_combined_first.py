"""Directed ellipsoid bootstrap with the combined first-coefficient gain."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

from flint import arb

import check_three_cell_ellipsoidal_phase_tilts as ellipsoidal


exact = ellipsoidal.exact
base = exact.base
RECEIPT = Path(__file__).with_name("three_cell_ellipsoidal_combined_first_verification.json.xz")


def combined_first_gain(stage):
    """Enclose the first coefficient on the available raw and mean caps."""
    previous = exact.first_gain_bound(stage)
    raw = arb(stage["mu_raw_profile_upper"]).upper()
    mean = arb(stage["mu_mean_upper"]).upper()
    sine = arb(3).sqrt()/2
    b = arb.pi()/2
    c = 9*(sine-arb.pi()/6)
    d = b*b-arb(5)/4
    a = 2*sine*c-arb(11)/4
    beta = 2*b*c/arb(6).sqrt()
    gamma = c*c/2
    if not (raw>mean**2 and a-d-gamma*mean**2-beta*mean >= 0):
        return previous

    lower,upper = Fraction(0),Fraction(8,3)
    for _ in range(23):
        midpoint = (lower+upper)/2
        q = base.enclose(midpoint)
        quadratic = q-d
        linear = beta*raw
        constant = (a-gamma*raw-q)*raw
        bracket = min(constant.lower(),(constant-linear*mean+quadratic*mean**2).lower())
        if quadratic > 0 and (linear/(2*quadratic)).lower()<=mean:
            bracket = min(bracket,(constant-linear**2/(4*quadratic)).lower())
        elif not (quadratic > 0 or quadratic <= 0):
            bracket = (constant-linear*mean+min(arb(0),quadratic.lower())*mean**2).lower()
        if bracket >= 0:
            lower=midpoint
        else:
            upper=midpoint
    return max(previous,base.enclose(lower).lower())


def certify_slab(left,right,declared_stages=None,declared_fields=None):
    with patch.dict(exact.CERTIFY.__globals__,{"first_gain_bound":combined_first_gain}):
        return ellipsoidal.certify_slab(left,right,declared_stages,declared_fields)


def pins():
    path=Path(__file__)
    return ellipsoidal.pins() | {path.name:sha256(path.read_bytes()).hexdigest()}


def replay_one(record):
    left,right=map(Fraction,record["rho"])
    check=certify_slab(left,right,record["stages"],record["ellipsoid_fields"])
    if check!=record:
        raise ValueError("The combined first-coefficient replay differs from the retained receipt")
    return check


verify=base.rescale(base.verify,"<ellipsoidal combined first verify>",{})
verify.__globals__.update(pins=pins,replay_one=replay_one)
main=base.rescale(base.main,"<ellipsoidal combined first command>",{})
main.__globals__.update(RECEIPT=RECEIPT,certify_slab=certify_slab,verify=verify,pins=pins)


if __name__=="__main__":
    main()
