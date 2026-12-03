"""Directed full-row comparison with balance and triangular modal support."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

from flint import arb, arb_poly

import check_three_cell_balanced_modal_tilts as balanced
import check_three_cell_full_row_tilts as base
import check_three_cell_full_row_triangle_support as triangle


EVEN_GAIN = Fraction(1,10)


RECEIPT = Path(__file__).with_name("three_cell_balanced_triangle_tilts_verification.json.xz")


def direction_amplitude_cap(lower, upper, index, angle_bins):
    """Combine the support bound with bounds on the two extreme components."""
    support_cap = balanced.direction_amplitude_cap(lower, upper, index, angle_bins)
    left = arb.pi()*index/(3*angle_bins)
    right = arb.pi()*(index+1)/(3*angle_bins)
    largest_component_lower = (2*right.cos()/arb(6).sqrt()).lower()
    smallest_component_magnitude_lower = (
        left.cos()/arb(6).sqrt()+left.sin()/arb(2).sqrt()
    ).lower()
    if largest_component_lower <= 0 or smallest_component_magnitude_lower <= 0:
        raise ValueError("Nonpositive component guarantee")
    ratio_cap = min((upper/largest_component_lower).upper(),
                    (lower/smallest_component_magnitude_lower).upper())
    denominator = balanced.AMPLITUDE_DENOMINATOR
    ratio_cap = Fraction(int((denominator*ratio_cap).ceil().unique_fmpz()), denominator)
    return min(support_cap, ratio_cap)


def phase_variance_gain(row, coefficients, center, norm, kappa, radius,
                        amplitude, slope, rho, panels=2048):
    """Lower bound the available C*V_2 gain from JR1."""
    trial = arb_poly(coefficients)
    row_polynomial = arb_poly(row)
    width = radius/panels
    constant = 4/norm.sqrt()
    phase_rate = 2*arb.pi()
    amplitude = arb(amplitude.numerator)/amplitude.denominator

    # Tail density ratio dmu_2/(W dn) and exact Gamma(2) tail mass.
    if not 2*kappa*radius**2 >= 3:
        raise ValueError("The degree-two density ratio may increase on the tail")
    exterior_ratio = (30*kappa.sqrt().upper()*radius**3*(-kappa*radius**2).exp()).upper()
    tilted_tail_mass = (radius**2).gamma_upper(arb(2), 1)
    tilted_mean_error = (exterior_ratio*tilted_tail_mass).sqrt().upper()

    ratio_bound = exterior_ratio
    mean = arb(0)
    second_lower = arb(0)
    error_squared = 4*exterior_ratio
    for i in range(panels):
        left = i*width
        x = left.union(left+width).nonnegative_part()
        denominator = row_polynomial(x)
        if not denominator > 0:
            raise ValueError("The degree-two row must be strictly positive")
        ratio_bound = max(ratio_bound, (4*x/denominator).upper())
        xphi = constant*(trial(x)-center*(kappa*x**2).exp())/denominator
        gaussian = (-x**2).exp()
        density_norm = 2*x*xphi**2*gaussian
        mean += 2*x**2*xphi*gaussian*width
        second_lower += density_norm.lower()*width
        factor = arb(4)
        if left > 0:
            factor = min(factor, (phase_rate**2*amplitude**2*abs(xphi).upper()**2
                                  /(4*left**2)).upper())
        error_squared += factor*density_norm.upper()*width

    variance_lower = (second_lower-(abs(mean).upper()+tilted_mean_error)**2).lower()
    if not variance_lower > 0:
        return arb(0)
    # With s=||phi-Ephi||_2, the ratio (s-delta)/(s+residual)
    # increases in s, so only a lower bound on s is needed.
    sigma = variance_lower.sqrt().lower()
    residual = (slope*ratio_bound.sqrt()).upper()
    numerator = (sigma-residual-error_squared.sqrt()).lower()
    if not numerator > 0:
        return arb(0)
    return (rho*arb.pi()*(numerator/(sigma+residual))**2).lower()


CERTIFY_WITH_EVEN = base.rescale(base.certify_slab, "<balanced triangular gains>", {
    "    gains={k:Fraction(0) for k in TILTS}": (
        "    gains={k:Fraction(0) for k in TILTS}\n"
        "    even_gain=Fraction(0)"
    ),
    "for order,coef in gains.items():": "for order,coef in (*gains.items(),(2,even_gain)):",
    'return dict(rho=list(map(str,(left,right))),stages=stages,': (
        'return dict(rho=list(map(str,(left,right))),stages=stages,'
        'even_gain=str(even_gain),'
    ),
    '        if new_first==first_gain and nxt==gains:': (
        '        next_even=max(even_gain, verified_even_gain())\n'
        '        if new_first==first_gain and nxt==gains and next_even==even_gain:'
    ),
    'squared_ratio_upper=stage["squared_ratio_upper"],prices=prices,': (
        'squared_ratio_upper=stage["squared_ratio_upper"],prices=prices,'
        'even_gain=str(next_even),'
    ),
    "first_gain,gains=new_first,nxt": "first_gain,gains,even_gain=new_first,nxt,next_even",
})


def certify_slab(left, right, declared_stages=None):
    original_prices = triangle.priced_triangle_bounds
    rho = None
    even_gain_ready = False

    def priced_bounds(*args, **kwargs):
        nonlocal even_gain_ready
        row, coefficients, center, norm, kappa, radius, amplitude, slope, _ = args
        if not even_gain_ready and amplitude <= Fraction(1,10) and slope <= arb(1)/4:
            bound = phase_variance_gain(row, coefficients, center, norm, kappa,
                                        radius, amplitude, slope, rho)
            even_gain_ready = bound >= base.enclose(EVEN_GAIN)
        return original_prices(*args, **kwargs)

    def verify_even_gain():
        return EVEN_GAIN if even_gain_ready else Fraction(0)

    def certify_with_phase(left, right):
        # The triangle initializer installs its scoped bindings before the call.
        nonlocal rho
        base.ctx.prec = base.cc10.PRECISION
        rho = base.enclose(left).union(base.enclose(right))
        CERTIFY_WITH_EVEN.__globals__.update(initialise=base.initialise,
                                            verified_even_gain=verify_even_gain)
        return CERTIFY_WITH_EVEN(left, right)

    with patch.object(base, "full_stage", balanced.AMPLITUDE_STAGE), \
         patch.object(base.central, "projected_component_cap",
                      balanced.projected_component_cap, create=True), \
         patch.object(base.central, "direction_amplitude_cap", direction_amplitude_cap,
                      create=True), \
         patch.object(base.cc10, "MAX_STAGES", balanced.MAX_STAGES), \
         patch.object(base, "certify_slab", certify_with_phase), \
         patch.object(triangle, "priced_triangle_bounds", priced_bounds):
        return triangle.certify_slab(left, right, declared_stages)


def pins():
    path = Path(__file__)
    return balanced.pins() | triangle.pins() | {path.name: sha256(path.read_bytes()).hexdigest()}


def replay_one(record):
    left, right = map(Fraction, record["rho"])
    check = certify_slab(left, right, record["stages"])
    if check != record:
        raise ValueError("The directed slab replay differs from the retained receipt")
    return check


verify = base.rescale(base.verify, "<balanced triangular modal verify>", {})
verify.__globals__.update(pins=pins, replay_one=replay_one)
main = base.rescale(base.main, "<balanced triangular modal command>", {})
main.__globals__.update(RECEIPT=RECEIPT, certify_slab=certify_slab, verify=verify, pins=pins)


if __name__ == "__main__":
    main()
