"""Directed local dual ball for DV6 on [197/250, 4/5]."""

from fractions import Fraction
from math import comb, factorial

from flint import arb, arb_mat, ctx

from check_three_cell_weighted_dv6_local_basin import (
    J,
    N,
    angular_scale,
    constants,
    denominator,
    enclose,
    gram_integrals,
    qcos,
    rates,
    tail_bound,
)


MOMENT_RADIUS = Fraction(3, 500)
RATE_STEP = Fraction(1, 4000)
RADIAL_PANELS_PER_UNIT = 100
ODD_GAINS = {
    1: Fraction(31, 50),
    3: Fraction(23, 50),
    5: Fraction(33, 100),
    7: Fraction(23, 100),
}


def angular_coefficients():
    first = []
    second = []
    for n in range(1, N + 1):
        frequencies = [(2 * k - n, Fraction(comb(n, k), 2**n)) for k in range(n + 1)]
        first.append(arb.pi() / 2 * enclose(
            sum(weight * abs(m) for m, weight in frequencies if m % 3)
        ))
        second.append(arb.pi()**2 / 3 * enclose(
            sum(weight * m**2 for m, weight in frequencies if m % 3 == 0)
        ))
    return first, second


def laguerre_upper(j, t_low, t_high):
    """Bound the absolute polynomial by its coefficients at the cell midpoint."""
    midpoint = (t_low + t_high) / 2
    radius = (t_high - t_low) / 2
    unshifted = [arb((-1)**k * comb(j, k)) / factorial(k) for k in range(j + 1)]
    absolute_sum = arb(0)
    for i in range(j + 1):
        shifted = sum(
            unshifted[k] * comb(k, i) * midpoint**(k - i)
            for k in range(i, j + 1)
        )
        absolute_sum += abs(shifted) * radius**i
    return absolute_sum


def adaptive_denominator(lo, hi):
    """A fixed lower quadratic denominator on positive support."""
    s = enclose(MOMENT_RADIUS)
    d = 1 - hi**2
    kappa_lo, kappa_hi = lo**2 / (1 - lo**2), hi**2 / d
    epsilon = hi**(2 * J + 2) * (1 + 1 / d)
    first, second = angular_coefficients()
    frequencies = range(1, N + 1)
    powers = [(arb(1) + arb(n) / 2).gamma() / factorial(n) for n in frequencies]
    lower_diagonal = [(2 * kappa_lo.sqrt())**n * powers[n - 1] for n in frequencies]
    upper_diagonal = [(2 * kappa_hi.sqrt())**n * powers[n - 1] for n in frequencies]
    upper_feature = [(2 * hi / d)**n / (d * factorial(n)) for n in frequencies]
    result = []
    for left, right, row, near_origin in denominator(lo, hi, steps=RADIAL_PANELS_PER_UNIT):
        tail = right is None
        right = left if tail else right
        xlo, xhi = kappa_lo * left**2, kappa_hi * right**2
        origin_power = int(near_origin)
        exp_lo, exp_hi = (-xhi).exp(), (-xlo).exp()
        if tail:
            global_cost = (1 - epsilon - tail_bound(xlo)).lower()
        else:
            odd_cost = sum(
                enclose(gain) * lower_diagonal[n - 1] * left**(n - origin_power) * exp_lo
                for n, gain in ODD_GAINS.items()
            )
            global_cost = max(
                enclose(Fraction(3, 20)).lower(), (odd_cost - epsilon).lower()
            )
            if xlo >= 1:
                global_cost = max(global_cost, (1 - epsilon - tail_bound(xlo)).lower())
        if near_origin:
            old_zero = kappa_lo * left * exp_lo
            new_zero = (1 - exp_hi) / right
            row += max(arb(0), (new_zero - old_zero).lower())

        # The normalized upper bound on P improves on the last half-line.
        P = arb.pi()**2 / 4 * sum(
            n * upper_feature[n - 1] * right**(2 * n - 2 * origin_power) * exp_hi**2
            for n in frequencies
        )
        penalty = 2 * s * P.sqrt()
        reserve = (global_cost - penalty).lower()
        assert reserve > 0
        if not tail and left > 0:
            angular_upper = sum(
                enclose(qcos[n - 1]) * upper_feature[n - 1] * right**(2 * n) * exp_hi**2
                for n in frequencies
            )
            if right < 1:
                radial_upper = (hi**2 / d) * (right**2).exp()
            else:
                radial_upper = sum(
                    hi**(2 * j) * laguerre_upper(j, left**2, right**2)**2
                    for j in range(1, J + 1)
                )
            feature_norm = (radial_upper + angular_upper).sqrt() + 1
            arc_loss = (arb.pi() * kappa_hi).sqrt() * right**(1 - origin_power) * exp_hi
            for _ in range(3):
                amplitude = 2 * s * feature_norm / (reserve * (left if near_origin else 1))
                if not amplitude < enclose(Fraction(1, 6)):
                    break
                derivative = arc_loss
                if not amplitude < enclose(Fraction(1, 12)):
                    c = (2 * arb.pi() * (enclose(Fraction(1, 3)) - amplitude.upper())).cos().upper()
                    derivative *= 4 * (c**2 * xhi + arb(1) / 2) * (c**2 * xlo).exp()
                loss = 2 * arb.pi() / 3 * derivative * amplitude
                loss += sum(
                    upper_diagonal[n - 1] * right**(n - origin_power) * exp_hi
                    * (first[n - 1] * amplitude + second[n - 1] * amplitude**2)
                    for n in frequencies
                )
                tighter = max(reserve, (row - loss - penalty).lower())
                if tighter == reserve:
                    break
                reserve = tighter
        result.append((left, None if tail else right, reserve, near_origin))
    return result


def compare(low_rate, high_rate):
    lo, hi = enclose(low_rate), enclose(high_rate)
    mid = enclose((low_rate + high_rate) / 2)
    rows = adaptive_denominator(lo, hi)
    floor = min(row[2] for row in rows)
    kappa_mid = mid**2 / (1 - mid**2)
    mu = [gram_integrals(rows, 1 + i * kappa_mid, 4 * J) for i in range(3)]
    functions = [
        (0, [(2 * k, hi**j * arb((-1)**k * comb(j, k)) / factorial(k))
             for k in range(j + 1)])
        for j in range(1, J + 1)
    ]
    functions.extend((1, [(n, angular_scale(mid, n))]) for n in range(1, N + 1))
    mean = [sum(coef * mu[e][i] for i, coef in poly) for e, poly in functions]
    squared_radius = arb(0)
    midpoint = arb_mat(J + N, J + N)
    for i, (e, p) in enumerate(functions):
        for j, (g, q) in enumerate(functions[:i + 1]):
            entry = sum(c * d * mu[e + g][u + w] for u, c in p for w, d in q)
            entry -= mean[i] * mean[j] / mu[0][0]
            midpoint[i, j] = midpoint[j, i] = entry.mid()
            squared_radius += (1 if i == j else 2) * entry.rad()**2
    square = midpoint * midpoint
    fourth = square * square
    eighth = fourth * fourth
    norm = (eighth * eighth).trace()**(arb(1) / 16) + squared_radius.sqrt()

    # Enclose angular derivatives in the lower-row weighted norm.
    kappa_lo = lo**2 / (1 - lo**2)
    beta = 1 + 2 * kappa_lo
    derivative_squared = arb(0)
    for n in range(1, N + 1):
        derivative_scale = arb(n) / (2 * lo) + (n + 1) * hi / (1 - hi**2)
        derivative_exponent = 2 * hi / (1 - hi**2)**2
        coefficients = (
            derivative_scale**2,
            2 * derivative_scale * derivative_exponent,
            derivative_exponent**2,
        )
        for k, coef in enumerate(coefficients):
            full = arb(n + k) + 1
            half = full - arb(1) / 2
            derivative_squared += angular_scale(hi, n)**2 * coef * (
                full.gamma() / beta**full + half.gamma() / beta**half
            ) / floor
    upper = (norm.sqrt() + (hi - lo) * derivative_squared.sqrt() / 2)**2
    shift_upper = (sum(value**2 for value in mean) / mu[0][0]**2).sqrt()
    return floor, shift_upper, upper


def feature_pressure():
    """Return a bound on squared moment divided by weighted profile distance."""
    lo, hi = map(enclose, rates)
    d = 1 - hi**2
    beta = 1 + 2 * lo**2 / (1 - lo**2)
    angular = arb(0)
    for n in range(1, N + 1):
        full, half = arb(n + 1), arb(n) + arb(1) / 2
        angular += (2 * hi / d)**n / (d * factorial(n)) * (
            full.gamma() / beta**full + half.gamma() / beta**half
        )
    return 2 * hi**2 / d + angular


def main():
    ctx.prec = 160
    constants()
    pressure = feature_pressure()
    assert pressure < 17
    print("moment pressure", pressure, flush=True)
    count = (rates[1] - rates[0]) / RATE_STEP
    assert count.denominator == 1
    upper_bounds = []
    for i in range(int(count)):
        left = rates[0] + i * RATE_STEP
        floor, shift, upper = compare(left, left + RATE_STEP)
        assert shift < 1 and upper < enclose(Fraction(497, 500))
        upper_bounds.append(upper.upper())
        print(left, floor, shift, upper, flush=True)
    print("maximum", max(upper_bounds), flush=True)


if __name__ == "__main__":
    main()
