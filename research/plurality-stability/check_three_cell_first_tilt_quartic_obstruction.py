"""Directed obstruction to the first-tilt quartic and CC5 test at rho=3/4.

The test retains the sharp quadratic aligned-arc row, the first odd
negative quartic term, and the exact first-tilt CC5 positive remainder
bound. A positive value of this upper envelope is an obstruction to
the test. The actual partition stability is outside the comparison here.
"""

from fractions import Fraction
from hashlib import sha256
import json
from math import comb, factorial
from pathlib import Path

from flint import arb, ctx

from check_three_cell_sharp_positive_arc_envelope import sharp_moments


THIRD_LABEL_NUMERATORS = (
    300, 232, 184, 163, 150, 140, 132, 125, 120, 114, 109, 104, 99, 95,
    91, 85, 80, 76, 70, 65, 59, 53, 47, 40, 32, 23, 12, 0,
)
DENOMINATOR = 300
CORRELATION = Fraction(3, 4)
ORDER = 128
PRECISION = 130


def enclose(value):
    return arb(value.numerator) / value.denominator


def shell_masses(shell_count, degree, variance):
    """Masses of the Gaussian annuli under the degree-dependent radial tilt."""
    shape = 1 + arb(degree) / 2
    tail = [arb(1)]
    for index in range(1, shell_count):
        endpoint = -enclose(Fraction(shell_count - index, shell_count)).log()
        tail.append((endpoint / variance).gamma_upper(shape, regularized=1))
    tail.append(arb(0))
    return [left - right for left, right in zip(tail, tail[1:])]


def radial_coefficient(degree, rho, variance):
    shape = 1 + arb(degree) / 2
    return variance * (2*rho)**degree * shape.gamma()**2 / factorial(degree)


def expectation(table, weights):
    total = arb(0)
    for i, wi in enumerate(weights):
        for j in range(i + 1):
            total += (1 if i == j else 2) * wi * weights[j] * table[i][j]
    return total


def joint_two_tilt_slack(profile, first_weights, second_weights, rho, variance):
    pi = arb.pi()
    eta = 31*pi**3/1000
    unit = rho*variance/(2*pi)
    masses = [[enclose(value) for value in row] for row in profile]
    vectors = [[value-arb(1)/3 for value in row] for row in masses]
    ell = [enclose(min(Fraction(1, 4), *row)) for row in profile]
    squares = [sum(value**2 for value in row) for row in vectors]
    central_mass = sum(w*l for w, l in zip(first_weights, ell))
    raw = sum(w*x for w, x in zip(first_weights, squares))
    central_raw = sum(w*l*x for w, l, x in zip(first_weights, ell, squares))
    mean = [sum(w*row[i] for w, row in zip(first_weights, vectors)) for i in range(3)]
    central_mean = [
        sum(w*l*row[i] for w, l, row in zip(first_weights, ell, vectors)) for i in range(3)
    ]
    first_variance = raw-sum(value**2 for value in mean)
    central = unit*eta*(2*central_raw+2*central_mass*raw
                        +4*sum(a*b for a, b in zip(mean, central_mean)))
    phase_deficits = []
    for harmonic, weights in enumerate((first_weights, second_weights), start=1):
        deficit = arb(0)
        for label in range(3):
            angles = [harmonic*pi*row[label] for row in masses]
            real = sum(w*theta.cos() for w, theta in zip(weights, angles))
            imaginary = sum(w*theta.sin() for w, theta in zip(weights, angles))
            deficit += 1-real**2-imaginary**2
        phase_deficits.append(deficit)
    negative = unit*(phase_deficits[0]/2-2*first_variance
                     +rho/(4*pi)*phase_deficits[1])
    return central, negative


def source_hashes():
    checker = Path(__file__).resolve()
    sources = (
        checker,
        checker.with_name("check_three_cell_sharp_positive_arc_envelope.py"),
        checker.with_name("check_three_cell_global_scalar_through_half.py"),
    )
    return {path.name: sha256(path.read_bytes()).hexdigest() for path in sources}


def certificate():
    ctx.prec = PRECISION
    shell_count = len(THIRD_LABEL_NUMERATORS)
    thirds = [Fraction(k, DENOMINATOR) for k in THIRD_LABEL_NUMERATORS]
    profile = [((1 - v)/2, (1 - v)/2, v) for v in thirds]
    assert all(min(row) >= 0 and sum(row) == 1 for row in profile)
    for label in range(3):
        assert sum(row[label] for row in profile) == Fraction(shell_count, 3)

    rho = enclose(CORRELATION)
    variance = 1 - rho**2
    pi = arb.pi()
    negative_moments, positive_moments = sharp_moments(ORDER)

    # The profile is indexed by the third-label mass. The other two
    # entries are equal, so a scalar displacement has squared norm
    # 3/2 times its square in the centered label plane.
    sum_squares = []
    difference_squares = []
    quartic = []
    central = []
    for left in thirds:
        sum_row, difference_row, quartic_row, central_row = [], [], [], []
        for right in thirds:
            total = left + right
            sum_square = Fraction(3, 2) * (total - Fraction(2, 3))**2
            distance_square = Fraction(3, 2) * (left - right)**2
            capped_minimum = min(Fraction(1, 2), total, 1 - total/2)
            sum_row.append(enclose(sum_square))
            difference_row.append(enclose(distance_square))
            quartic_row.append(enclose(distance_square * (1 - distance_square/2)))
            central_row.append(enclose(capped_minimum * sum_square))
        sum_squares.append(sum_row)
        difference_squares.append(difference_row)
        quartic.append(quartic_row)
        central.append(central_row)

    first_weights = shell_masses(shell_count, 1, variance)
    second_weights = shell_masses(shell_count, 2, variance)
    third_weights = shell_masses(shell_count, 3, variance)
    first_quartic = rho*variance/(2*pi) * expectation(quartic, first_weights)
    third_quartic = 7*variance*rho**3/(12*pi) * expectation(quartic, third_weights)
    first_central = 31*pi**3/1000 * rho*variance/(2*pi) * expectation(central, first_weights)

    sharp = arb(0)
    full_quartic = arb(0)
    for degree in range(ORDER + 1):
        weights = shell_masses(shell_count, degree, variance)
        factor = radial_coefficient(degree, rho, variance) / 4
        uniform_moment = arb(0) if degree % 2 else arb(comb(degree, degree//2)) / 2**degree
        sharp += factor * (
            positive_moments[degree] * expectation(sum_squares, weights)
            - negative_moments[degree] * expectation(difference_squares, weights)
        )
        full_quartic += factor * (
            (negative_moments[degree] - uniform_moment) * expectation(quartic, weights)
        )

    # The absolute angular moments are at most one. Bound the total
    # remaining radial coefficients by summing the even and odd tails
    # with a common upper bound on the same-parity ratio.
    ratio = rho**2 * (1 + arb(1)/(ORDER + 2))
    assert ratio < 1
    tail = (
        (radial_coefficient(ORDER + 1, rho, variance)
         + radial_coefficient(ORDER + 2, rho, variance)) / (1 - ratio)
    ).upper()
    sharp_error = 2*tail/3
    quartic_error = tail/4
    sharp += (-sharp_error).union(sharp_error)
    full_quartic += (-quartic_error).union(quartic_error)

    restricted = sharp - first_quartic - first_central
    degree_three = restricted - third_quartic
    full = sharp - full_quartic - first_central
    joint_central, joint_negative = joint_two_tilt_slack(
        profile, first_weights, second_weights, rho, variance
    )
    joint_two_tilt = sharp-joint_central-joint_negative
    assert joint_two_tilt < 0
    assert restricted > arb(14)/100000
    assert degree_three < 0
    assert full < -arb(2)/1000

    return {
        "status": "pass",
        "rho": str(CORRELATION),
        "shell_count": shell_count,
        "shell_gaussian_mass": str(Fraction(1, shell_count)),
        "third_label_numerators": THIRD_LABEL_NUMERATORS,
        "third_label_denominator": DENOMINATOR,
        "Gaussian_label_masses": ["1/3"] * 3,
        "series_order": ORDER,
        "arb_precision_bits": PRECISION,
        "sharp_quadratic": str(sharp),
        "first_quartic": str(first_quartic),
        "third_quartic": str(third_quartic),
        "full_quartic": str(full_quartic),
        "first_central": str(first_central),
        "first_tilt_envelope": str(restricted),
        "degree_three_envelope": str(degree_three),
        "full_quartic_envelope": str(full),
        "joint_central": str(joint_central),
        "joint_negative": str(joint_negative),
        "joint_two_tilt_envelope": str(joint_two_tilt),
        "series_tail": str(tail),
        "source_sha256": source_hashes(),
    }


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
