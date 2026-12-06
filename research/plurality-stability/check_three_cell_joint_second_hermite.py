"""Directed two-coordinate bound on the aligned second Hermite weight."""

from fractions import Fraction

from flint import arb, ctx


def ball(number):
    number = Fraction(number)
    return arb(number.numerator) / number.denominator


def envelope_checks():
    ctx.prec = 100
    thresholds = ((arb(3) / 2).log(), arb(3).log())
    tails = (ball(Fraction(2, 3)), ball(Fraction(1, 3)))
    low, high = -tails[0] * thresholds[0], tails[1] * thresholds[1]
    reference = (low, -low - high, high)
    gaps = tuple(reference[j + 1] - reference[j] for j in range(2))
    angle_cap = 9 / (16 * arb.pi() ** 2)
    assert 2 * thresholds[0] > ball(Fraction(3, 4))
    assert 2 * thresholds[1] > ball(Fraction(3, 4))
    assert -low < ball(Fraction(1, 2)) and high < ball(Fraction(1, 2))

    # Additional implications use a radial threshold and an angular cap.
    conditioned = tuple(
        (ball(Fraction(radial)), ball(Fraction(angular)))
        for radial, angular in ((".21", ".017"), (".213", ".0086"), (".215", ".0035"))
    )
    cap = ball(Fraction(259, 1000))
    boxes = [(Fraction(0), Fraction(1, 2), Fraction(0), Fraction(1, 2), 0)]
    accepted = excluded = 0
    deepest = 0

    def crossing(weight, threshold, upper):
        upper = ball(upper)
        moved = (weight * upper).sqrt()
        if upper > weight:
            moved = weight
        elif not upper < weight:
            # At the crossing either algebraic branch meets continuously.
            return max(
                (2 * threshold * weight + upper - weight / 2).upper(),
                (2 * threshold * moved + upper - moved**2 / (weight + moved)).upper(),
            )
        return (2 * threshold * moved + upper - moved**2 / (weight + moved)).upper()

    while boxes:
        x0, x1, y0, y1, depth = boxes.pop()
        deepest = max(deepest, depth)
        if (
            ball(2 * x0 - y1) > gaps[0]
            or ball(2 * y0 - x1) > gaps[1]
            or ball(x0) > -low
            or ball(y0) > high
        ):
            excluded += 1
            continue
        radial = difference = arb(0)
        for x in (x0, x1):
            for y in (y0, y1):
                h = (ball(x), ball(y - x), -ball(y))
                radial = max(radial, sum((bj + hj)**2 for bj, hj in zip(reference, h)).upper())
                difference = max(difference, sum(hj**2 for hj in h).upper())
        crossings = crossing(tails[0], thresholds[0], x1) + crossing(tails[1], thresholds[1], y1)
        angular = (
            ball(Fraction(3, 8)) * difference.sqrt()
            + ball(Fraction(5, 8)) * arb(2).sqrt() * crossings
        ) ** 2
        if not angular < angle_cap:
            angular = angle_cap
        if (
            radial + angular < cap
            and all(radial < limit or angular < bound for limit, bound in conditioned)
        ):
            accepted += 1
            continue
        assert depth < 40, (x0, x1, y0, y1, radial, angular)
        if x1 - x0 >= y1 - y0:
            split = (x0 + x1) / 2
            boxes.extend(((x0, split, y0, y1, depth + 1), (split, x1, y0, y1, depth + 1)))
        else:
            split = (y0 + y1) / 2
            boxes.extend(((x0, x1, y0, split, depth + 1), (x0, x1, split, y1, depth + 1)))
    print("Joint aligned W2 cap .259 verified.", accepted, excluded, deepest)


def chord_and_spectral_example():
    from check_three_cell_scaled_hermite_chord import simplex_terms

    left = ball(Fraction(223, 250))
    right = ball(Fraction(23, 25))
    second_weight = ball(Fraction(259, 1000))
    total = ball(Fraction(2, 3))
    v_left, derivative, _ = simplex_terms(left)
    v_right, _, _ = simplex_terms(right)
    h_left = v_left / left - second_weight * left
    h_right = v_right / right - second_weight * right
    slope = (left * derivative - v_left - second_weight * left**2) / (2 * left**3)
    debit = right * (h_right - h_left - slope * (right**2 - left**2))
    assert debit < ball(Fraction(".001562"))

    high = 400
    p = (left - left**high, left**3 - left**high)
    q = (1 - high * left**(high - 1), 3 * left**2 - high * left**(high - 1))
    v = v_left - second_weight * left**2 - (total - second_weight) * left**high
    d = derivative - 2 * second_weight * left - (total - second_weight) * high * left**(high - 1)
    determinant = p[0] * q[1] - p[1] * q[0]
    assert determinant > 0
    first_weight = (v * q[1] - d * p[1]) / determinant
    third_weight = (d * p[0] - v * q[0]) / determinant
    high_weight = total - first_weight - second_weight - third_weight
    assert 0 < first_weight < ball(Fraction(".145"))
    assert first_weight < 9 / (8 * arb.pi())
    assert 0 < third_weight < ball(Fraction(".163"))
    assert 0 < high_weight < ball(Fraction(".103"))
    assert first_weight + 2 * second_weight + 3 * third_weight < ball(Fraction("1.16"))

    exponent = ball(Fraction(high - 1, 2))
    curvature = 4 * high_weight * exponent * (exponent - 1) * left ** (high - 2)
    assert curvature < second_weight - 9 / (16 * arb.pi()**2)
    assert high_weight * right**high < ball(Fraction(1, 10**14))

    perimeter = ball(Fraction("1.44")) * (2 / arb.pi()).sqrt()
    low_rate_slope = ball(Fraction(".58"))
    tail = ball(Fraction(".103"))
    small_angle = ball(Fraction(".15"))
    middle = ball(Fraction(".55"))
    norm = (1 / (4 * (1 - small_angle**2 / 2))).sqrt()
    # The Padé upper for 1-exp(-x) bounds the tail by norm * sqrt(high).
    assert norm < ball(Fraction(".51"))
    assert low_rate_slope * small_angle + tail * ball(Fraction(".51")) * 20 < perimeter
    assert low_rate_slope * middle + tail / small_angle < perimeter
    assert low_rate_slope + tail / middle < perimeter
    assert total < perimeter
    print("New tangent debit:", debit)
    print("Finite spectral obstruction:", first_weight, third_weight, high_weight)


if __name__ == "__main__":
    envelope_checks()
    chord_and_spectral_example()
