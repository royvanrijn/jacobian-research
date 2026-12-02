"""Directed interface comparison for the signed three-cell contact operator."""

from hashlib import sha256
import json
from pathlib import Path
import platform

import flint
from flint import arb, ctx


PRECISION = 128
PANELS = 32768
CUTOFF = 8


def normal_cdf(value):
    return (1 + (value / arb(2).sqrt()).erf()) / 2


def reciprocal_row_moments():
    """Enclose I_j = integral R^j/a_K(R) dnu(R), for j from zero to four."""
    pi = arb.pi()
    phi0 = 1 / (2 * pi).sqrt()
    sigma = arb(7).sqrt() / 4
    scale = (arb(3) / 4) / sigma
    root_three = arb(3).sqrt()
    width = arb(CUTOFF) / PANELS

    def density(value):
        return phi0 * (-value**2 / 2).exp()

    # S15 gives B >= 3*phi(0)/2. Also u B'(u) <= 3*phi(0)*phi(1)/2.
    row_lower = scale * (3 * phi0 / 2) * (5 - 16 * density(arb(1))) / 21
    assert row_lower > arb(9) / 250
    moments = [arb(0) for _ in range(5)]
    for index in range(PANELS):
        radius = (index * width).union((index + 1) * width)
        u = scale * radius
        reflected = density(root_three * u / 2) * normal_cdf(-u / 2)
        value = 2 * phi0 * normal_cdf(u) + reflected
        derivative = 3 * phi0 * density(u) / 2 - 3 * u * reflected / 4
        row = scale * (5 * value - 16 * u * derivative) / 21
        assert row > 0
        panel = width * (-radius**2 / 2).exp() / (2 * pi * row)
        for degree in range(5):
            moments[degree] += panel * radius**degree

    argument = arb(CUTOFF)**2 / 2
    for degree in range(5):
        shape = arb(degree + 1) / 2
        tail = argument.gamma_upper(shape) * arb(2)**(shape - 1) / (2 * pi * row_lower)
        moments[degree] += arb(0).union(tail)
    return moments, row_lower


def retained_block_bounds(moments):
    """Return the finite-rank norms in the ordinary balance and rotation gauges."""
    i0, i1, i2, i3, i4 = moments
    centered_second = i2 - i1**2 / i0
    diagonal_first = arb(3) / 4 * centered_second
    diagonal_second = arb(27) / 128 * (i4 - i2**2 / i0)
    off_diagonal = (arb(81) / 512).sqrt() * (i3 - i1 * i2 / i0)
    standard = (diagonal_first + diagonal_second + (
        (diagonal_first - diagonal_second)**2 + 4 * off_diagonal**2
    ).sqrt()) / 2
    return {
        'planar_sign': (arb(9) / 64 * (i4 - i3**2 / i2), '2/25'),
        'planar_standard': (standard, '3/4'),
        'extra_sign_degree_one': (arb(9) / 16 * i2, '67/100'),
        'extra_standard_degree_one': (arb(9) / 32 * centered_second, '13/100'),
        'extra_standard_degree_two': (arb(9) / 16 * i0, '4/5'),
    }


def contact_cutoff():
    """Check the exact simplex slope and the normal-tail maximum bounds."""
    rho = arb(3) / 4
    pi = arb.pi()
    upper_angle = (-rho).acos()
    lower_angle = (rho / 2).acos()
    stability = arb(1) / 3 + 3 * (upper_angle**2 - lower_angle**2) / (4 * pi**2)
    derivative = 3 / (2 * pi**2) * (
        upper_angle / (1 - rho**2).sqrt() + lower_angle / (2 * (1 - rho**2 / 4).sqrt())
    )
    contact = 2 * (stability - arb(1) / 3) / rho - derivative
    contact_floor = arb(2473) / 10000
    assert contact > contact_floor

    lo = arb(612) / 1000
    hi = arb(6121) / 10000
    phi_lo = (-lo**2 / 2).exp() / (2 * pi).sqrt()
    phi_hi = (-hi**2 / 2).exp() / (2 * pi).sqrt()
    assert phi_lo / normal_cdf(-lo) > 2 * lo
    assert phi_hi / normal_cdf(-hi) < 2 * hi
    normal_tail_bound = phi_lo**2 / normal_cdf(-hi)
    assert normal_tail_bound < arb(81) / 200
    impurity_cutoff = arb(61) / 200
    assert (8 / pi**2) * impurity_cutoff < contact_floor
    assert arb(81) / 100 * impurity_cutoff < contact_floor
    return {
        'simplex_stability_enclosure': stability.str(18),
        'simplex_slope_enclosure': derivative.str(18),
        'contact_centroid_enclosure': contact.str(18),
        'contact_centroid_strict_lower': '2473/10000',
        'normal_tail_maximizer_bracket': ['612/1000', '6121/10000'],
        'normal_tail_maximum_enclosure_upper': normal_tail_bound.str(18),
        'normal_tail_maximum_strict_upper': '81/200',
        'impurity_cutoff': '61/200',
    }


def sign_reversal():
    """Check a negative normal slope for eta=1/3 at rho=4/5."""
    radius = arb(7) / 10
    phi0 = 1 / (2 * arb.pi()).sqrt()
    reflected = phi0 * (-3 * radius**2 / 8).exp() * normal_cdf(-radius / 2)
    value = 2 * phi0 * normal_cdf(radius) + reflected
    derivative = 3 * phi0**2 * (-radius**2 / 2).exp() / 2 - 3 * radius * reflected / 4
    elasticity = radius * derivative / value
    assert elasticity > arb(2) / 25
    return {'rho': '4/5', 'scaled_ray_radius': '7/10',
            'excess_elasticity': elasticity.str(18), 'threshold': '2/25'}


def main():
    ctx.prec = PRECISION
    moments, row_lower = reciprocal_row_moments()
    bounds = retained_block_bounds(moments)
    for enclosure, upper_bound in bounds.values():
        assert enclosure < arb(upper_bound)
    path = Path(__file__)
    sources = (
        path,
        path.with_name('SIMPLEX_INTERFACE_SYMMETRY.md'),
        path.with_name('THREE_CELL_CORRELATION_CONTACT.md'),
        path.with_name('THREE_CELL_DEFICIT_AND_PERIMETER.md'),
    )
    print(json.dumps({
        'status': 'pass',
        'rho': '3/4',
        'eta': '1/3',
        'precision_bits': PRECISION,
        'panels': PANELS,
        'radial_cutoff': CUTOFF,
        'python': platform.python_version(),
        'python_flint': flint.__version__,
        'modified_row_lower': row_lower.str(18),
        'reciprocal_row_moments': [moment.str(16) for moment in moments],
        'retained_blocks': {
            name: {'norm_enclosure': enclosure.str(16), 'strict_upper_bound': upper_bound}
            for name, (enclosure, upper_bound) in bounds.items()
        },
        'common_strict_upper_bound': '4/5',
        'right_contact_cutoff': contact_cutoff(),
        'fixed_eta_sign_reversal': sign_reversal(),
        'source_sha256': {source.name: sha256(source.read_bytes()).hexdigest()
                          for source in sources},
    }, indent=2))


if __name__ == '__main__':
    main()
