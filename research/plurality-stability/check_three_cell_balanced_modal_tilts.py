"""Directed multi-tilt comparison with an ordinary-balance modal amplitude cap."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

from flint import arb, arb_poly
import numpy as np

import check_three_cell_full_row_tilts as base


RECEIPT = Path(__file__).with_name("three_cell_balanced_modal_tilts_verification.json.xz")
AMPLITUDE_PANELS = 1024
AMPLITUDE_RADIUS = 6
AMPLITUDE_DENOMINATOR = 10**7
MAX_STAGES = 160


def propose_prices(coefficients, kappa):
    """Approximate quantiles propose two prices for the directed upper bound."""
    trial = np.array([float(c.mid()) for c in coefficients])
    grid = (np.arange(1600) + .5)/320
    kmid = float(kappa.mid())
    values = np.polynomial.polynomial.polyval(grid, trial)*np.exp(-kmid*grid**2)
    order = np.argsort(values)
    weights = 2*grid*np.exp(-(1-kmid)*grid**2)/320
    cumulative = np.cumsum(weights[order])
    return tuple(
        arb(values[order[np.searchsorted(cumulative, p*cumulative[-1])]])
        for p in (1/3, 2/3)
    )


def projected_component_cap(coefficients, norm, kappa):
    """Enclose both signs of each coordinate of the centered modal coefficient."""
    trial = arb_poly(coefficients)
    radius = arb(AMPLITUDE_RADIUS)
    rate = 1-kappa
    width = radius/AMPLITUDE_PANELS
    edges = [i*width for i in range(AMPLITUDE_PANELS+1)]
    lower_price, upper_price = propose_prices(coefficients, kappa)

    def mass(left, right):
        return ((-rate*left**2).exp()-(-rate*right**2).exp())/rate

    def integrated_trial(left, right):
        # The two exponents cancel exactly in the trial integral.
        return sum(
            coefficient*((left**2).gamma_upper(arb(i)/2+1)
                         -(right**2).gamma_upper(arb(i)/2+1))
            for i,coefficient in enumerate(coefficients) if coefficient != 0
        )

    def price_integral(price, sign):
        # Open intervals with a fixed sign are merged and integrated exactly.
        # At a possible crossing, enclose the positive and negative branches.
        total = arb(0)
        start = None
        sign_on_run = None

        def run_value(left, right, positivity):
            value = sign*(integrated_trial(left, right)-price*mass(left, right))
            return (2*value/3 if positivity else -value/3).upper()

        for left,right in zip(edges, edges[1:]):
            point = left.union(right)
            value = sign*(trial(point)*(-kappa*point**2).exp()-price)
            positivity = True if value >= 0 else False if value <= 0 else None
            if start is not None and positivity != sign_on_run:
                total += run_value(start, left, sign_on_run)
                start = None
            if positivity is None:
                total += max((value*2/3).upper(),(-value/3).upper())*mass(left,right)
            elif start is None:
                start, sign_on_run = left, positivity
        if start is not None:
            total += run_value(start, radius, sign_on_run)

        tail_trial = sum(abs(c)*(radius**2).gamma_upper(arb(i)/2+1)
                         for i,c in enumerate(coefficients))
        tail_mass = (-rate*radius**2).exp()/rate
        total += arb(2)/3*(tail_trial + abs(price)*tail_mass)
        return (total/norm.sqrt()).upper()

    return price_integral(lower_price,-1),price_integral(upper_price,1)


def direction_amplitude_cap(lower, upper, index, angle_bins):
    """Bound the sorted-label support in an interval of directions."""
    left = arb.pi()*index/(3*angle_bins)
    right = arb.pi()*(index+1)/(3*angle_bins)
    a = arb(3)*upper/arb(6).sqrt()
    b = (2*lower-upper)/arb(2).sqrt()
    if b <= 0 or b*left.cos()-a*left.sin() <= 0:
        cap = (a*left.cos()+b*left.sin()).upper()
    elif b*right.cos()-a*right.sin() >= 0:
        cap = (a*right.cos()+b*right.sin()).upper()
    else:
        cap = (a*a+b*b).sqrt().upper()
    return Fraction(int((AMPLITUDE_DENOMINATOR*cap).ceil().unique_fmpz()),
                    AMPLITUDE_DENOMINATOR)


AMPLITUDE_STAGE = base.rescale(base.full_stage, "<ordinary-balance modal cap>", {
    "    scale=4*d/norm.sqrt()": (
        "    scale=4*d/norm.sqrt()\n"
        "    component_caps=projected_component_cap(coefficients,norm,kappa)\n"
        "    direction_index=-1"
    ),
    "        if not clip(enclose(right))>h*h:\n"
    "            return None\n"
    "        while right-left>Q(1,15000):": (
        "        direction_index+=1\n"
        "        right=direction_amplitude_cap(*component_caps,direction_index,angle_bins)\n"
        "        clip_endpoint=clip(enclose(right))>h*h\n"
        "        while clip_endpoint and right-left>Q(1,15000):"
    ),
})


def certify_slab(left, right, declared_prices=None):
    with patch.object(base,"full_stage",AMPLITUDE_STAGE), \
         patch.object(base.central,"projected_component_cap",projected_component_cap,create=True), \
         patch.object(base.central,"direction_amplitude_cap",direction_amplitude_cap,create=True), \
         patch.object(base.cc10,"MAX_STAGES",MAX_STAGES):
        return base.certify_slab(left,right,declared_prices)


def pins():
    paths = (Path(__file__),Path(base.__file__))
    return base.pins() | {path.name:sha256(path.read_bytes()).hexdigest() for path in paths}


def replay_one(record):
    left, right = map(Fraction, record["rho"])
    check = certify_slab(left, right, [stage["prices"] for stage in record["stages"]])
    if check != record:
        raise ValueError("The directed slab replay differs from the retained receipt")
    return check


verify = base.rescale(base.verify,"<ordinary-balance modal verify>",{})
verify.__globals__.update(pins=pins,replay_one=replay_one)
main = base.rescale(base.main,"<ordinary-balance modal command>",{})
main.__globals__.update(RECEIPT=RECEIPT,certify_slab=certify_slab,verify=verify,pins=pins)


if __name__=="__main__":
    main()
