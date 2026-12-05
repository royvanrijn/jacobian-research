"""Verify the aligned and consecutive-arc quadratic signs for a radial trial."""

from fractions import Fraction

from flint import arb, ctx


CUTOFF = Fraction(4811, 5000)
SCALE = 1000
PANELS = 273


def enclose(value):
    return arb(value.numerator) / value.denominator


def quadrant_integrals(correlation):
    sine = (1 - correlation**2).sqrt()
    angle = arb.pi() / 2 + correlation.asin()
    unweighted = angle / (2 * sine)
    weighted = 1 / sine**2 + correlation * angle / sine**3
    weighted_derivative = (
        3 * correlation / sine**4
        + angle / sine**3
        + 3 * correlation**2 * angle / sine**5
    )
    return unweighted, weighted, weighted_derivative


def aligned_coefficient(noise):
    rate = (1 - noise**2).sqrt()
    reflected = -rate / 2
    angle = arb.pi() - noise.asin()
    unweighted, weighted, _ = quadrant_integrals(reflected)
    return (
        noise * angle / (1 + rate)
        + 2 * (1 + reflected) * unweighted
        - 2 * arb.pi() * noise / (1 - reflected)
        + arb.pi() * noise**2 * weighted
    )


def aligned_derivative(noise):
    rate = (1 - noise**2).sqrt()
    reflected = -rate / 2
    angle = arb.pi() - noise.asin()
    unweighted, weighted, weighted_derivative = quadrant_integrals(reflected)
    rate_derivative = -noise / rate
    reflected_derivative = -rate_derivative / 2
    angle_derivative = -1 / rate
    return (
        (angle + noise * angle_derivative) / (1 + rate)
        - noise * angle * rate_derivative / (1 + rate)**2
        + 2 * reflected_derivative * (unweighted + (1 + reflected) * weighted / 2)
        - 2 * arb.pi() / (1 - reflected)
        - 2 * arb.pi() * noise * reflected_derivative / (1 - reflected)**2
        + 2 * arb.pi() * noise * weighted
        + arb.pi() * noise**2 * weighted_derivative * reflected_derivative
    )


def verify():
    ctx.prec = 256
    cutoff = enclose(CUTOFF)
    noise = (1 - cutoff**2).sqrt()
    noise_upper = arb(PANELS) / SCALE
    assert noise < noise_upper
    aligned = aligned_coefficient(noise)
    assert aligned > enclose(Fraction(1, 2500))

    derivative_upper = max(
        aligned_derivative((arb(k) / SCALE).union(arb(k + 1) / SCALE)).upper()
        for k in range(PANELS)
    )
    assert derivative_upper < enclose(Fraction(-182, 100))

    # Use Z(p) <= pi/4 and J(p) <= 1 on p <= 0.
    adjusted = (
        (4 * arb.pi() / 3 + noise_upper * arb.pi() / 3) / (1 + cutoff)
        + noise_upper * arb.pi()
        - 4 * arb.pi() / 3
    )
    assert adjusted < -1
    print("aligned at cutoff", CUTOFF, aligned.lower())
    print("monotonic derivative in sqrt(1-r^2)", derivative_upper)
    print("consecutive-arc quadratic divided by sqrt(1-r^2)", adjusted.upper())


if __name__ == "__main__":
    verify()
