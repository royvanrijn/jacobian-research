#!/usr/bin/env python3
"""Directed scalar checks for balanced winner masks and depth recursion."""

from fractions import Fraction

from flint import arb, ctx


def exact(value):
    exact_value = Fraction(value)
    return arb(exact_value.numerator) / exact_value.denominator


def survival(x):
    return (x / arb(2).sqrt()).erfc() / 2


def density(x):
    return (-x*x/2).exp() / (2*arb.pi()).sqrt()


def normal_quantile_lower(mass):
    left, right = arb(0), arb(12)
    if not survival(left) > mass or not survival(right) < mass:
        raise ValueError("The halfspace quantile is outside the integration bracket")
    for _ in range(48):
        middle = (left+right)/2
        value = survival(middle)
        if value > mass:
            left = middle
        elif value < mass:
            right = middle
        else:
            raise ValueError("Ambiguous directed Gaussian quantile")
    return left


def conditional_probability_upper(rate, proportion, mass, panels=4096):
    """Upper bound J_rate(proportion*mass, mass)/(proportion*mass)."""
    source = normal_quantile_lower(mass)
    target = normal_quantile_lower(proportion*mass)
    stop = arb(8)
    if not arb(2).sqrt() < target < stop:
        raise ValueError("The curvature estimate assumes target > sqrt(2)")
    sigma = (1-rate*rate).sqrt()
    slope = rate/sigma
    length = stop-target
    width = length/panels
    total = arb(0)
    for i in range(panels):
        x = target+(i+arb(1)/2)*width
        total += density(x)*survival((source-rate*x)/sigma)

    # The factors x^2*phi(x), x*phi(x), and phi(x) are decreasing.
    # Also |z|*phi(z) <= phi(0) for all z.
    curvature = density(target)*(target*target+1
                                +2*target*slope*density(arb(0))
                                +slope*slope*density(arb(0)))
    error = length*width*width*curvature/24
    return ((width*total+error+survival(stop))/(proportion*mass)).upper()


def check_mask(lower, upper, pressure, depth_coefficient):
    first, last = map(exact, (lower, upper))
    pressure, depth_coefficient = map(arb, (pressure, depth_coefficient))
    # Gaussian mass of both forward strips exceeds half the mismatch.
    strip = (arb(1)/2-survival(exact("9/10")))*4*density(exact("1/250"))
    if not strip > arb(1)/2:
        raise ValueError("The two persistent source labels are not forced")
    sigma = (1-last*last).sqrt()
    reference_lipschitz = (2/arb.pi()).sqrt()*last/sigma
    patch_kernel = ((exact("9/10")**2+exact("1/250")**2)/2).exp()/(sigma*sigma)
    if not 4*reference_lipschitz+patch_kernel < pressure:
        raise ValueError("The price enclosure failed")

    score_at_cutoff = (arb(1)/2-survival(2*first*exact("1/10")/(1-first*first).sqrt()))/2
    proportional_score = 10*score_at_cutoff
    core_kernel = arb(2).exp()/(sigma*sigma)
    total = pressure+core_kernel
    mismatch_ceiling = exact("3/200000")
    if not (total*mismatch_ceiling < score_at_cutoff
            and total < depth_coefficient*proportional_score):
        raise ValueError("The core depth enclosure failed")
    print(f"Mask [{lower},{upper}], price < {pressure} D, B2 depth < {depth_coefficient} D")


def check_recursion(low, high, pressure, initial_depth, next_depth, proportion):
    lower, upper, pressure, h, H, multiplier = map(
        exact, (low, high, pressure, initial_depth, next_depth, proportion)
    )
    mismatch_ceiling = exact("3/200000")
    mass_ceiling = mismatch_ceiling/2
    sigma = (1-lower*lower).sqrt()
    gap = lower*H-h
    if not 0 < h < H or not gap > 0:
        raise ValueError("The recursive depth is outside the certified range")
    own_score = arb(1)/3-2*pressure*mismatch_ceiling/3-survival(gap/sigma)
    two_set = conditional_probability_upper(upper, multiplier, mass_ceiling)
    if not two_set < own_score:
        raise ValueError("The two-set bound does not force the desired contraction")
    print(f"Recursion [{low},{high}], h={initial_depth}, H={next_depth}, factor={proportion}, "
          f"Borell upper {two_set}, own-score lower {own_score.lower()}")


def check_mass_only_obstruction():
    rate = exact("9/10")
    sigma = (1-rate*rate).sqrt()
    D = exact("3/200000")
    pressure = arb(15)
    q_limit = exact("22/5")
    if not survival(q_limit) < D/2:
        raise ValueError("The halfspace quantile ceiling failed")
    # Allow the largest adverse price and the maximum pure pair reference gap.
    depth = exact("19/100")
    contrast_threshold = (arb(1)/2-survival(rate*depth/sigma))+pressure*D/2
    conditional_lower = survival((1-rate)*q_limit/sigma)
    if not contrast_threshold < conditional_lower:
        raise ValueError("The diagonal is no longer feasible in the mass-only relaxation")
    if not survival(rate*depth/sigma) > arb(1)/3+2*pressure*D/3:
        raise ValueError("The own-score threshold is positive on the limiting binary arm")
    # On a far-forward binary collar the spectator score tends to zero.
    # This transfer meets both winner inequalities, with room in the mass budget.
    reference_j = survival(rate*depth/sigma)
    reassignment = exact("77/500")
    if not (reference_j+reassignment > 1-reference_j-reassignment > 0
            and reassignment < conditional_lower):
        raise ValueError("The simultaneous contrast witness failed")
    print(f"Mass-only witness at rho=9/10, H<=19/100, mass D/2: "
          f"contrast threshold <= {contrast_threshold.upper()}, "
          f"diagonal Borell ratio >= {conditional_lower.lower()}, "
          f"joint contrast witness {reassignment}")


if __name__ == "__main__":
    ctx.prec = 160
    check_mask("9/10", "9/10", 15, 68)
    check_mask("9/10", "91/100", 16, 75)
    check_mask("9/10", "19/20", 26, 128)
    check_recursion("9/10", "9/10", "15", "7/1000000", "7/5", "4/5")
    check_recursion("9/10", "91/100", "16", "7/1000000", "17/10", "19/20")
    check_mass_only_obstruction()
