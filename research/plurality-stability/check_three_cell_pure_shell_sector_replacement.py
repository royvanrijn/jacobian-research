"""Directed kernel bounds for replacing a radial shell by common sectors."""

from fractions import Fraction

from flint import arb, ctx


ctx.prec = 128
LOW = Fraction(223, 250)
HIGH = Fraction(118, 125)
SLABS = 52
PANELS = 160


def enclose(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def i1_head(argument):
    term = argument / 2
    subtotal = term
    for degree in range(1, 21):
        term *= argument * argument / (4 * degree * (degree + 1))
        subtotal += term
    return subtotal


def tail_upper(low, high):
    cutoff = (enclose(Fraction(19, 10)) / (1 - low * low)).lower()
    mean = (enclose(Fraction(7, 10)) * high * high / (1 - high * high)).upper()
    gamma_term = (-cutoff).exp()
    gamma_tail = gamma_term
    poisson_term = (-mean).exp()
    result = poisson_term * gamma_tail
    degree_limit = 50
    for degree in range(1, degree_limit + 1):
        gamma_term *= cutoff / degree
        gamma_tail += gamma_term
        poisson_term *= mean / degree
        result += poisson_term * gamma_tail
    return result + poisson_term * mean / (degree_limit + 1) / (1 - mean / (degree_limit + 2))


def main():
    phase = [1 - (arb.pi() * enclose(Fraction(j, PANELS))).cos()
             for j in range(PANELS + 1)]
    half = enclose(Fraction(1, 2))
    shell_end = enclose(Fraction(7, 10))
    width_square = (shell_end.sqrt() - half.sqrt()) ** 2
    assert (-half).exp() - (-shell_end).exp() > enclose(Fraction(109, 1000))
    angular_lower = arb(10)
    mixed_upper = arb(0)
    radial_tail_upper = arb(0)
    for j in range(SLABS):
        low = enclose(LOW + (HIGH - LOW) * Fraction(j, SLABS))
        high = enclose(LOW + (HIGH - LOW) * Fraction(j + 1, SLABS))
        rate = low.union(high)
        variance = 1 - rate * rate
        kappa = rate * rate / variance
        frequency = 2 * rate / variance
        difference_squared = (rate / (1 + rate)) ** 2
        lower = (frequency * half).lower()
        upper = (frequency * shell_end).upper()
        exponentials = [(-lower * value).exp() for value in phase[:-1]]
        multiplier = (2 * rate * shell_end / (1 + rate)).exp() / variance
        assert multiplier < 19
        derivative = (multiplier / PANELS) * (
            difference_squared * sum(exponentials)
            + kappa * frequency * sum(value * weight for value, weight
                                      in zip(phase[1:], exponentials, strict=True))
        )
        assert derivative < 25, (rate, derivative)
        mixed_upper = max(mixed_upper, derivative.upper())

        exponent = rate / (1 + rate) - rate / variance * width_square
        for index in range(PANELS):
            left = ((PANELS - index) * lower + index * upper) / PANELS
            right = ((PANELS - index - 1) * lower + (index + 1) * upper) / PANELS
            first_mode = exponent.exp() / variance * (-right).exp() * i1_head(left)
            assert first_mode > 1, (rate, index, first_mode)
            angular_lower = min(angular_lower, first_mode.lower())

        tail = tail_upper(low, high)
        assert tail < enclose(Fraction(36, 1000)), (rate, tail)
        radial_tail_upper = max(radial_tail_upper, tail.upper())

    print("K1 >", angular_lower.str(10), "absolute mixed radial derivative <", mixed_upper.str(10))
    print("Conditional radial tail <", radial_tail_upper.str(10), "on", SLABS, "correlation slabs")


if __name__ == "__main__":
    main()
