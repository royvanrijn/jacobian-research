"""Directed additive phase continuation with the polynomial second-tilt floors."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

from flint import arb

import check_three_cell_ellipsoidal_additive_phase as phase
import check_three_cell_positive_tilt_shape as polynomial
from check_three_cell_positive_tilt_shape import SHAPES


RECEIPT = Path(__file__).with_name("three_cell_polynomial_tilt_extension_verification.json.xz")


def second_tilt_floor(raw, mean):
    m = mean.upper()
    r = raw.upper()
    if not r > 0:
        return arb(0)
    root6 = arb(6).sqrt()
    p = 3*m/(4*root6)
    d = arb(1)/8-p
    b = arb(1)/24
    c = arb(9)/32
    cubic = arb(0)
    if d > 0:
        cubic = (b-c*p/(d+c)).lower()*phase.base.enclose(SHAPES[0][0])

    def quartic(beta, factor):
        beta = phase.base.enclose(beta)
        c4 = (3-beta)/(4*root6)
        # Minimize -c4*m + m^2/(12*r) over the possible mean magnitudes.
        if m <= 6*c4*r:
            price = (-c4*m+m**2/(12*r)).lower()
        else:
            price = (-3*r*c4**2).lower()
        cost = (arb(1)/24+beta/48+min(arb(0),((2-3*beta)/16).lower())
                -3*beta*r/8+price)
        return (cost*phase.base.enclose(factor)).lower()

    return max(arb(0), cubic.lower(),
               *(quartic(beta,factor) for factor,beta in SHAPES[1:]))


reprice = phase.base.rescale(phase.repricing, "<second tilted polynomial floor>", {
    "                extra=ap_variance(upper)":
        """                extra=ap_variance(upper)
                if use_tilt_means:
                    mean=(state["amplitude"]*state["bank"].tilted_mean_coefficients[degree]).upper()
                    bound=second_tilt_floor(upper,mean)
                    extra=max(extra,bound)""",
})

reprice.__globals__["second_tilt_floor"] = second_tilt_floor


def certify_slab(left, right, declared_stages=None, declared_fields=None, *, use_tilt_means=True):
    with patch.object(phase,"repricing",reprice):
        return phase.certify_slab(left,right,declared_stages,declared_fields,use_tilt_means=use_tilt_means)


def pins():
    paths = (Path(__file__), Path(polynomial.__file__))
    return phase.pins() | {path.name: sha256(path.read_bytes()).hexdigest() for path in paths}


def replay_one(record):
    left, right = map(Fraction, record["rho"])
    check = certify_slab(left, right, record["stages"], record["ellipsoid_fields"],
                         use_tilt_means=record["joint_tilted_means"])
    if check != record:
        raise ValueError("The polynomial second-tilt replay differs from the retained receipt")
    return check


verify = phase.base.rescale(phase.base.verify, "<polynomial second-tilt replay>", {})
verify.__globals__.update(pins=pins, replay_one=replay_one)
main = phase.base.rescale(phase.base.main, "<polynomial second-tilt command>", {})
main.__globals__.update(RECEIPT=RECEIPT, certify_slab=certify_slab, verify=verify, pins=pins)


if __name__ == "__main__":
    polynomial.main()
    main()
