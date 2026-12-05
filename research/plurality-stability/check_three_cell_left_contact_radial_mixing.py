from flint import arb, ctx


def rat(numerator, denominator=1):
    return arb(numerator) / denominator


def simplex_head_and_derivative(rate):
    pi = arb.pi()
    a = (-rate).acos()
    b = (rate / 2).acos()
    value = 3 * (a**2 - b**2) / (4 * pi**2)
    derivative = (3 / (2 * pi**2)) * (
        a / (1 - rate**2).sqrt() + b / (2 * (1 - rate**2 / 4).sqrt())
    )
    return value, derivative


def main():
    ctx.prec = 128
    lower_contact = rat(22, 25)
    upper_contact = rat(9, 10)
    probe = rat(999, 1000)
    periods = 10**8

    value, derivative = simplex_head_and_derivative(lower_contact)
    ratio = probe / lower_contact
    disagreement_cap = rat(2, 3) - ratio * (
        value + (ratio - 1) * (lower_contact * derivative - value)
    )
    assert disagreement_cap < rat(1098, 10000)

    # Both terms in the numerator of E_n/n decrease for n >= periods.
    assert arb(periods).log() < 19
    assert arb(38).sqrt() < 7

    def width_error(residual_variance):
        return (rat(52) / (4 * periods * residual_variance) + rat(1, 2 * periods)) / 2

    separated_by = rat(1, 9) - width_error(1 - probe) - disagreement_cap
    assert separated_by > rat(13, 10000)
    assert width_error(1 - upper_contact) < rat(1, 10**6)

    old_cap = rat(1, 9) + rat(1, 10**6)
    simplex_disagreement = rat(2, 3) - simplex_head_and_derivative(upper_contact)[0]
    assert simplex_disagreement > rat(209, 1000)
    assert simplex_disagreement > old_cap
    # The smallest reserve for the old path test occurs at q = 4.
    assert 4 * simplex_disagreement - old_cap > rat(2, 3)

    value, derivative = simplex_head_and_derivative(upper_contact)
    angle_rate = (arb.pi() / 8).cos()
    ratio = angle_rate / upper_contact
    four_step_disagreement = rat(2, 3) - ratio**2 * (
        value + (ratio - 1) * (upper_contact * derivative - 2 * value)
    )
    four_step_excess_cap = 4 * four_step_disagreement - rat(2, 3)
    assert four_step_excess_cap < rat(70113, 10**6)
    assert 4 * simplex_disagreement - rat(2, 3) > rat(170060, 10**6)

    print(f"high-rate disagreement upper bound: {disagreement_cap}")
    print(f"three-type exclusion margin lower bound: {separated_by}")
    print(f"one-step width upper bound: {old_cap}")
    print(f"simplex disagreement at the upper contact rate: {simplex_disagreement}")


if __name__ == "__main__":
    main()
