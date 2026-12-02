"""Directed purity cut for the exact aligned-arc objective through 17/20."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import platform

import flint
from flint import arb, ctx


PRECISION = 128
SLAB_WIDTH = Fraction(1, 20000)
RADIAL_CAPS = (
    Fraction(216369, 10**6),
    Fraction(152889, 10**6),
    Fraction(123865, 10**6),
)
BANDS = (
    (Fraction(69, 100), Fraction(3, 4), 3,
     Fraction(11, 50), Fraction(73, 500), Fraction(21, 20), Fraction(73, 100)),
    (Fraction(3, 4), Fraction(17, 20), 4,
     Fraction(3, 20), Fraction(9, 100), Fraction(67, 50), Fraction(59, 100)),
)


def ball(value):
    return arb(value.numerator)/value.denominator


def simplex(rho):
    return arb(1)/3+3*((-rho).acos()**2-(rho/2).acos()**2)/(4*arb.pi()**2)


def sorted_weight_squared(top_third, top_two_thirds):
    return top_third**2+(top_two_thirds-top_third)**2+top_two_thirds**2


def radial_caps():
    second = sorted_weight_squared(2*(arb(3)/2).log()/3, arb(3).log()/3)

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

    def sixth_top(mass, threshold, starts):
        def polynomial(t):
            return 1-3*t+3*t*t/2-t**3/6-threshold

        def primitive(t):
            return (-t).exp()*(threshold+t-t*t+t**3/6)

        roots = []
        for start in starts:
            left, right = arb(start)/10**7, arb(start+1)/10**7
            assert polynomial(left)*polynomial(right) < 0
            roots.append(left.union(right))
        first, second, third = roots
        assert 0 < first < second < third
        return mass*threshold + (primitive(first)-primitive(arb(0))
                                 +primitive(third)-primitive(second)).upper()

    sixth = sorted_weight_squared(
        sixth_top(arb(1)/3, arb(25119)/10**5, (2904122, 24856762, 62239114)),
        sixth_top(arb(2)/3, -arb(44898)/10**5, (7239939, 18764001, 63996058)),
    )
    return second, fourth, sixth


def verify_band(left, right, order, mixing, impurity, quantile, odd_first_ratio):
    count = (right-left)/SLAB_WIDTH
    assert count.denominator == 1
    e, q, odd_first = ball(impurity), ball(quantile), ball(odd_first_ratio)
    assert q > 1 and (q/arb(2).sqrt()).erfc()/2 > e
    assert (-q*q).exp()/(arb.pi()*e) < odd_first
    mix_impurity = 2*e-3*e**2/2
    m = ball(mixing)
    limit = (2/(3*m)).log()
    first_cap = 64*limit.gamma_upper(arb(3)/2)**2/(9*arb.pi()**2)

    mix_gaps, impurity_gaps = [], []
    for index in range(int(count)):
        lo = ball(left+index*SLAB_WIDTH)
        hi = ball(left+(index+1)*SLAB_WIDTH)
        rho = lo.union(hi)
        radial_tail = rho**(2*order)
        base = arb(1)/3+2*radial_tail/3+sum(
            (rho**(2*k)-radial_tail)*ball(cap)
            for k, cap in enumerate(RADIAL_CAPS[:order-1], 1)
        )
        mixing_coefficient = rho**2-radial_tail
        odd_coefficient = ((rho-rho**3)*odd_first-(rho**2-rho**3)).upper()
        baseline_gap = simplex(lo)-base
        mix_gaps.append((baseline_gap-mixing_coefficient*m-(rho-rho**2)*first_cap).lower())
        impurity_gaps.append((baseline_gap-mixing_coefficient*mix_impurity
                              -max(arb(0), odd_coefficient)*e).lower())
    mix_gap, impurity_gap = min(mix_gaps), min(impurity_gaps)
    assert mix_gap > 0 and impurity_gap > 0
    return {
        "correlation": [str(left), str(right)],
        "slabs": int(count),
        "first_omitted_radial_degree": 2*order,
        "mixing_cap": str(mixing),
        "mixing_cut_gap_lower": str(mix_gap),
        "impurity_cap": str(impurity),
        "impurity_cut_gap_lower": str(impurity_gap),
    }


def certificate():
    ctx.prec = PRECISION
    for enclosure, cap in zip(radial_caps(), RADIAL_CAPS):
        assert enclosure < ball(cap)
    source = Path(__file__)
    return {
        "status": "pass",
        "python": platform.python_version(),
        "python_flint": flint.__version__,
        "precision_bits": PRECISION,
        "slab_width": str(SLAB_WIDTH),
        "radial_caps": [str(cap) for cap in RADIAL_CAPS],
        "bands": [verify_band(*band) for band in BANDS],
        "source_sha256": {source.name: sha256(source.read_bytes()).hexdigest()},
    }


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
