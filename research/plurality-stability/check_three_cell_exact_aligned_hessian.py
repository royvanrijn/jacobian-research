"""Directed exact Hessian and finite-width bounds for aligned radial profiles."""

from fractions import Fraction
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
import platform

import flint
from flint import arb, arb_mat, ctx


PRECISION = 120
HESSIAN_ROW_RADIUS = 8
MASS_BOX_ROW_RADIUS = 14
ANGULAR_PANELS = 32
# Correlation bounds, slab width, norm cap, mass cap, degree, row mesh, trace power.
BANDS = (
    (Fraction(69, 100), Fraction(3, 4), Fraction(1, 100), Fraction(21, 25), Fraction(0), 500, 16, 8),
    (Fraction(3, 4), Fraction(17, 20), Fraction(1, 200), Fraction(93, 100), Fraction(0), 500, 16, 8),
    (Fraction(69, 100), Fraction(73, 100), Fraction(1, 200), Fraction(99, 100), Fraction(149, 500), 360, 24, 24),
    (Fraction(73, 100), Fraction(93, 125), Fraction(1, 500), Fraction(124, 125), Fraction(149, 500), 360, 24, 24),
    (Fraction(93, 125), Fraction(751, 1000), Fraction(1, 1000), Fraction(997, 1000), Fraction(149, 500), 360, 24, 24),
    (Fraction(69, 100), Fraction(4, 5), Fraction(1, 100), Fraction(243, 250), Fraction(21, 100), 320, 16, 12),
    (Fraction(4, 5), Fraction(21, 25), Fraction(1, 500), Fraction(989, 1000), Fraction(21, 100), 480, 20, 24),
    (Fraction(21, 25), Fraction(17, 20), Fraction(1, 1000), Fraction(999, 1000), Fraction(21, 100), 560, 24, 24),
)


def ball(value):
    return arb(value.numerator)/value.denominator


def hessian_step_row(rho, panels_per_unit):
    scale = rho/(1+rho**2).sqrt()
    floor = arb(3)/2
    result = []
    for k in range(HESSIAN_ROW_RADIUS*panels_per_unit+1):
        left = arb(k)/panels_per_unit
        u = left*scale
        shape = (-u).erfc()+(-3*u*u/4).exp()*(u/2).erfc()/2
        row = shape.lower() if k else floor
        assert row >= floor > 0
        result.append((left, 1/row))
    return result, floor


def angular_steps(mass_cap):
    negative, positive = [], []
    for k in range(1, ANGULAR_PANELS+1):
        left, right = arb(k-1)/ANGULAR_PANELS, arb(k)/ANGULAR_PANELS
        weight = (1-left)**2-(1-right)**2
        negative.append((weight, (2*arb.pi()*mass_cap*right).cos()))
        positive.append((2*weight/3, (arb.pi()*(arb(2)/3-2*mass_cap*right)).cos()))
        positive.append((weight/3, (arb.pi()*(arb(2)/3+mass_cap*left)).cos()))
    leading_cosine = negative[0][1]
    assert leading_cosine > 0
    assert all((cosine > 0 or cosine < 0) and abs(cosine) < leading_cosine
               for _, cosine in negative[1:]+positive)
    return leading_cosine, negative, positive


def mixture_step_row(low_scale, high_scale, leading_cosine, negative, positive, panels_per_unit):
    # The leading term has exact zero exponential decay after rescaling.
    leading_weight = negative[0][0]*leading_cosine
    terms = [(w*c, c, leading_cosine**2-c**2) for w,c in negative[1:]]
    terms += [(-w*c, c, leading_cosine**2-c**2) for w,c in positive]
    assert all(decay > 0 for _, _, decay in terms)
    result = []
    last = MASS_BOX_ROW_RADIUS*panels_per_unit
    floor = arb(2)
    for k in range(last+1):
        left, right = arb(k)/panels_per_unit, arb(k+1)/panels_per_unit
        lo, hi = left*low_scale, right*high_scale
        bound = leading_weight*(-leading_cosine*lo).erfc()
        for coefficient, cosine, decay in terms:
            if coefficient > 0:
                if k < last:
                    endpoint = lo if cosine > 0 else hi
                    bound += coefficient*(-decay*hi**2).exp()*(-cosine*endpoint).erfc()
            else:
                assert coefficient < 0
                if cosine < 0:
                    erfc_cap = (-cosine*lo).erfc()
                else:
                    erfc_cap = (-cosine*hi).erfc() if k < last else arb(2)
                bound += coefficient*(-decay*lo**2).exp()*erfc_cap
        lower = bound.lower()
        assert lower > 0
        floor = min(floor, lower)
        result.append((left, 1/lower))
    return result, floor


def moments(step_row, exponent, order):
    """Moments of 2 exp(-exponent*y^2) divided by the lower step row."""
    sums = [arb(0) for _ in range(order+1)]
    for index, (left, weight) in enumerate(step_row):
        jump = weight if index == 0 else weight-step_row[index-1][1]
        argument = exponent*left**2
        tail = [arb.pi().sqrt()*argument.sqrt().erfc()/exponent.sqrt(),
                (-argument).exp()/exponent]
        boundary = left*tail[1]
        for k in range(2, order+1):
            tail.append(boundary+arb(k-1)*tail[k-2]/(2*exponent))
            boundary *= left
        for k, moment in enumerate(tail[:order+1]):
            sums[k] += jump*moment
    return sums


def moment_enclosures(step_row, low_exponent, high_exponent, order):
    upper = moments(step_row, low_exponent, order)
    lower = moments(step_row, high_exponent, order)
    return [l.lower().union(u.upper()) for l, u in zip(lower, upper)]


def slab_bound(left, right, cap, order, panels_per_unit, exponent):
    low, high = ball(left), ball(right)
    if cap:
        c, negative, positive = angular_steps(ball(cap))
        low_scale = low/(1+(low*c)**2).sqrt()
        high_scale = high/(1+(high*c)**2).sqrt()
        step_row, floor = mixture_step_row(low_scale, high_scale, c, negative, positive, panels_per_unit)
    else:
        c = arb(1)
        negative, positive = [(arb(1), c)], [(arb(1), -arb(1)/2)]
        step_row, floor = hessian_step_row(low, panels_per_unit)

    low_base, high_base = 1+(low*c)**2, 1+(high*c)**2
    prefactor = 2/(low*arb.pi().sqrt()*low_base.sqrt())
    feature_ratio = 2*high/high_base
    tail_ratio = c*feature_ratio
    assert 0 < tail_ratio < 1

    plain = moments(step_row, arb(1), 2*order)
    low_exponent = 1-high**2/high_base
    high_exponent = 1-low**2/low_base
    once = moment_enclosures(step_row, low_exponent, high_exponent, order)
    twice, = moment_enclosures(step_row, 2*low_exponent-1, 2*high_exponent-1, 0)
    assert twice > 0
    terms = negative+positive
    roots = []
    for n in range(order+1):
        coefficient = sum(weight*cosine**n for weight, cosine in terms)
        assert coefficient > 0
        roots.append((prefactor*coefficient*feature_ratio**n/(2*factorial(n))).sqrt())

    midpoint = arb_mat(order+1, order+1)
    radius_squared = arb(0)
    for i, first in enumerate(roots):
        for j in range(i+1):
            entry = first*roots[j]*(plain[i+j]-once[i]*once[j]/twice)
            midpoint[i,j] = midpoint[j,i] = entry.mid()
            radius_squared += (1 if i == j else 2)*entry.rad()**2
    finite_error = radius_squared.sqrt().upper()
    square = midpoint*midpoint
    fourth_power = square*square
    eighth_power = fourth_power*fourth_power
    if exponent == 8:
        trace = eighth_power.trace()
    else:
        assert exponent in (12, 24)
        left_power, right_power = fourth_power, eighth_power
        if exponent == 24:
            left_power, right_power = eighth_power, eighth_power*eighth_power
        trace = sum(left_power[i,j]*right_power[j,i]
                    for i in range(order+1) for j in range(order+1))
    assert trace > 0
    finite_norm = trace.upper()**(arb(1)/exponent)
    first_omitted = order+1
    # The retained coefficients are positive. Bound the omitted ones in absolute value.
    coefficient_tail = negative[0][0]+sum(
        weight*(abs(cosine)/c)**first_omitted for weight, cosine in negative[1:]+positive
    )
    tail = (prefactor*coefficient_tail*tail_ratio**first_omitted
            /(2*floor*arb(first_omitted).sqrt()*(1-tail_ratio)))
    return (finite_norm+finite_error+tail).upper()


def certificate():
    ctx.prec = PRECISION
    bands = []
    for left, right, width, cap, mass_cap, order, panels_per_unit, exponent in BANDS:
        count = (right-left)/width
        assert count.denominator == 1
        bounds = [slab_bound(left+k*width, left+(k+1)*width, mass_cap, order, panels_per_unit, exponent) for k in range(int(count))]
        maximum = max(bounds)
        assert maximum < ball(cap)
        bands.append({
            "correlation": [str(left), str(right)],
            "slab_width": str(width),
            "maximum_label_deviation": str(mass_cap),
            "mode_order": order,
            "row_panels_per_unit": panels_per_unit,
            "trace_power": exponent,
            "slabs": int(count),
            "operator_upper_enclosure": str(maximum),
            "required_cap": str(cap),
        })

    source = Path(__file__)
    return {
        "status": "pass",
        "python": platform.python_version(),
        "python_flint": flint.__version__,
        "precision_bits": PRECISION,
        "angular_panels": ANGULAR_PANELS,
        "hessian_row_radius": HESSIAN_ROW_RADIUS,
        "mass_box_row_radius": MASS_BOX_ROW_RADIUS,
        "bands": bands,
        "source_sha256": {source.name: sha256(source.read_bytes()).hexdigest()},
    }


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
