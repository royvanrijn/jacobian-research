"""Directed feasibility cuts for balanced radial profiles at rho=3/4."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx


RHO = Fraction(3, 4)
SIMPLEX_LOWER = Fraction(67098608, 100000000)
RADIAL_SECOND_CAP = Fraction(216369, 1000000)
RADIAL_FOURTH_CAP = Fraction(152889, 1000000)
MIXING_CUTOFF = Fraction(11, 50)
IMPURITY_CUTOFF = Fraction(73, 500)


def enclose(value):
    if isinstance(value, Fraction):
        return arb(value.numerator)/value.denominator
    return arb(value)


def stability_lines(*, first=None, odd=None, angular_second=None,
                    radial_second=None, radial_fourth=None):
    """Return pairs of slope and intercept for stability bounds in M."""
    rho = enclose(RHO)
    r2 = enclose(RADIAL_SECOND_CAP).upper()
    r4 = enclose(RADIAL_FOURTH_CAP).upper()
    if radial_second is not None:
        r2 = min(r2, enclose(radial_second).upper())
    if radial_fourth is not None:
        r4 = min(r4, enclose(radial_fourth).upper())
    base = arb(1)/3+2*rho**6/3+(rho**2-rho**6)*r2+(rho**4-rho**6)*r4
    lines = [(rho-rho**6, base)]

    if first is not None:
        first = enclose(first)
        lines.append((rho**2-rho**6, base+(rho-rho**2)*first))
    if odd is not None:
        odd = enclose(odd)
        first_upper = odd.upper() if first is None else min(odd.upper(), first.upper())
        lines.append((rho**2-rho**6, base-(rho**2-rho**3)*odd
                      +(rho-rho**3)*first_upper))
        if angular_second is not None:
            lines.append((rho**4-rho**6, base+(rho**3-rho**4)*odd
                          +(rho-rho**3)*first_upper
                          +(rho**2-rho**4)*enclose(angular_second)))
    return lines


def stability_upper(mixing, **moments):
    """Return a stability upper endpoint from enclosures of the moments.

    For the aligned objective, all moments refer to the centered-arc
    indicators. For an ordinary partition, all moments refer to its
    own indicators. An omitted moment only removes its refinement.
    """
    mixing = enclose(mixing)
    return min((slope*mixing+intercept).upper()
               for slope, intercept in stability_lines(**moments))


def contender_mixing_floor(**moments):
    """Return a lower endpoint on M for a box containing a contender."""
    floor = enclose(MIXING_CUTOFF).lower()
    target = enclose(SIMPLEX_LOWER)
    for slope, intercept in stability_lines(**moments):
        floor = max(floor, ((target-intercept)/slope).lower())
    return floor


def exclude_aligned_profile(mixing, *, impurity=None, **moments):
    """Return True only when the entire supplied moment box is subcritical."""
    def at_most(value, cutoff):
        if isinstance(value, (int, Fraction)):
            return value <= cutoff
        return enclose(value).upper() <= enclose(cutoff).lower()

    if at_most(mixing, MIXING_CUTOFF):
        return True
    if impurity is not None and at_most(impurity, IMPURITY_CUTOFF):
        return True
    return stability_upper(mixing, **moments) < enclose(SIMPLEX_LOWER)


def simplex_value():
    rho = enclose(RHO)
    pi = arb.pi()
    return arb(1)/3+3*((-rho).acos()**2-(rho/2).acos()**2)/(4*pi**2)


def sorted_weight_squared(top_third, top_two_thirds):
    return top_third**2+(top_two_thirds-top_third)**2+top_two_thirds**2


def radial_caps():
    """Evaluate the sorted-thirds bounds for the second and fourth modes."""
    a = (arb(3)/2).log()
    b = arb(3).log()
    second = sorted_weight_squared(2*a/3, b/3)

    def fourth_top(mass):
        complement = 1-mass
        u = (complement+(complement**2+4*(-arb(4)).exp()).sqrt())/2
        left = -u.log()
        right = 4-left
        assert 0 < left < 2

        def primitive(x):
            return x*(x-2)*(-x).exp()/2

        return primitive(right)-primitive(left)

    fourth = sorted_weight_squared(fourth_top(arb(1)/3), fourth_top(arb(2)/3))
    return second, fourth


def certificate():
    ctx.prec = 128
    simplex = simplex_value()
    r2, r4 = radial_caps()
    assert r2 < enclose(RADIAL_SECOND_CAP)
    assert r4 < enclose(RADIAL_FOURTH_CAP)
    assert simplex > enclose(SIMPLEX_LOWER)

    rho = RHO
    base4 = Fraction(1, 3)+2*rho**4/3+(rho**2-rho**4)*Fraction(11, 50)
    original_cut_upper = Fraction(12877, 19200)
    assert base4+(rho-rho**4)/6 == original_cut_upper
    assert (rho**2-rho**4)*512 == 126 and (rho-rho**2)*512 == 96
    assert base4+Fraction(37, 512) == original_cut_upper
    assert enclose(original_cut_upper) < simplex
    original_impurity = Fraction(4, 45)
    assert 2*original_impurity-3*original_impurity**2/2 < Fraction(1, 6)

    base6 = (Fraction(1, 3)+2*rho**6/3+(rho**2-rho**6)*RADIAL_SECOND_CAP
             +(rho**4-rho**6)*RADIAL_FOURTH_CAP)
    new_cut_upper = base6+Fraction(469, 4096)
    assert (rho**2-rho**6)*4096 == 1575 and (rho-rho**2)*4096 == 768
    assert (rho**2-rho**3)*4096 == 576 and (rho-rho**3)*4096 == 1344
    assert enclose(new_cut_upper) < enclose(SIMPLEX_LOWER)
    assert (rho**4-rho**6)*4096 == 567 and (rho**3-rho**4)*4096 == 432
    assert (rho**2-rho**4)*4096 == 1008

    quantile_test = arb(21)/20
    lower_tail = (quantile_test/arb(2).sqrt()).erfc()/2
    odd_first_ratio = Fraction(73, 100)
    assert lower_tail > enclose(IMPURITY_CUTOFF)
    assert (-quantile_test**2).exp()/(arb.pi()*enclose(IMPURITY_CUTOFF)) < enclose(odd_first_ratio)
    impurity_mixing = 2*IMPURITY_CUTOFF-3*IMPURITY_CUTOFF**2/2
    odd_coefficient = (rho-rho**3)*odd_first_ratio-(rho**2-rho**3)
    assert odd_coefficient > 0
    impurity_upper = base6+(rho**2-rho**6)*impurity_mixing+odd_coefficient*IMPURITY_CUTOFF
    assert enclose(impurity_upper) < enclose(SIMPLEX_LOWER)
    limit = (2/(3*enclose(MIXING_CUTOFF))).log()
    first_cap = 64*limit.gamma_upper(arb(3)/2)**2/(9*arb.pi()**2)
    mixing_upper = stability_upper(MIXING_CUTOFF, first=first_cap)
    assert mixing_upper < enclose(SIMPLEX_LOWER)

    assert exclude_aligned_profile(Fraction(0))
    assert exclude_aligned_profile(impurity_mixing, impurity=IMPURITY_CUTOFF)
    assert exclude_aligned_profile(Fraction(1, 5), first=Fraction(1, 5))
    assert exclude_aligned_profile(Fraction(1, 4), odd=Fraction(1, 8),
                                   first=Fraction(1, 10))
    assert exclude_aligned_profile(Fraction(3, 10), odd=Fraction(1, 5),
                                   first=Fraction(1, 10), angular_second=Fraction(1, 50))
    simplex_moments = dict(first=9/(8*arb.pi()), odd=Fraction(1, 2),
                           angular_second=9/(16*arb.pi()**2),
                           radial_second=Fraction(0), radial_fourth=Fraction(0))
    assert stability_upper(Fraction(2, 3), **simplex_moments) > simplex
    assert not exclude_aligned_profile(Fraction(2, 3), **simplex_moments)
    assert contender_mixing_floor(**simplex_moments) < enclose(Fraction(2, 3))
    assert contender_mixing_floor(odd=Fraction(1, 5), first=Fraction(1, 10),
                                  angular_second=Fraction(1, 50)) > enclose(Fraction(3, 10))

    source = Path(__file__)
    return {
        "status": "pass",
        "rho": str(RHO),
        "arb_precision_bits": ctx.prec,
        "simplex": str(simplex),
        "simplex_lower": str(SIMPLEX_LOWER),
        "radial_second_bound": str(r2),
        "radial_fourth_bound": str(r4),
        "original_cut_stability_upper": str(original_cut_upper),
        "new_integer_cut_stability_upper": str(new_cut_upper),
        "impurity_cutoff": str(IMPURITY_CUTOFF),
        "impurity_cut_stability_upper": str(impurity_upper),
        "odd_first_ratio_cap": str(odd_first_ratio),
        "mixing_cutoff": str(MIXING_CUTOFF),
        "mixing_cut_first_weight_cap": str(first_cap),
        "mixing_cut_stability_upper": str(mixing_upper),
        "source_sha256": {source.name: sha256(source.read_bytes()).hexdigest()},
    }


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
