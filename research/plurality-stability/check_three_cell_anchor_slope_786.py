"""Directed relative slope at .786 for fixed-width profiles."""

from fractions import Fraction

from flint import arb, ctx

from check_three_cell_two_anchor_curvature import flat, initial_row_data


def max_upper(a, b):
    return max(a.upper(), b.upper())


def profile_slope_bound(panels=5000, row_panels=1400):
    """Bound the transfer slope relative to the original .786 row."""
    anchor = Fraction(393, 500)
    r0 = arb(anchor.numerator) / anchor.denominator
    right = arb(197) / 250
    q = arb(169) / 200
    a = (1 - q) / (1 + q)
    b = q / (1 - q ** 2)
    d, kappa, row = initial_row_data(anchor, anchor)
    sd = d.sqrt()
    floor = flat.base.enclose(flat.EXTERIOR_FLOOR)
    cutoff = 10 * sd
    cutoff_in_rows = 14
    if not (10 * r0 > 7 and flat.flat_row_lower(arb(7)) > floor):
        raise ValueError("The fixed exterior row floor was not verified")
    if not (q > right and 2 * a * cutoff ** 2 > 1):
        raise ValueError("The spectral probe or decreasing exterior bound failed")

    # Positive core samples indexed by the scaled variable y.
    exponent = kappa - a * d
    if not exponent > 0:
        raise ValueError("The directed integrand bound uses a positive exponent")
    core_step = arb(10) / panels
    core = []
    for j in range(panels):
        lo, hi = j * core_step, (j + 1) * core_step
        lower = row(lo).lower()
        if not lower > 0:
            raise ValueError("The core row lower bound failed")
        coefficient = 8 * d * core_step * (exponent * hi ** 2).exp() / lower
        core.append((lo, hi, coefficient.upper()))

    def exact_exterior(x):
        total = a + b
        mean = b * x / total
        shift = cutoff - mean
        gaussian = (-a * b * x ** 2 / total).exp()
        return gaussian / floor * (
            (-total * shift ** 2).exp() / total
            + mean * (arb.pi() / total).sqrt() * (total.sqrt() * shift).erfc()
        )

    row_maximum = arb(0)
    observation_step = arb(cutoff_in_rows) / row_panels
    for j in range(row_panels):
        lo, hi = j * observation_step, (j + 1) * observation_step
        total = exact_exterior(sd * lo.union(hi)).upper()
        for start, end, size in core:
            distance = max(arb(0), (lo - end).lower(), (start - hi).lower())
            total += size * (-b * d * distance ** 2).exp()
        row_maximum = max_upper(row_maximum, total)

    exterior_density = 2 * cutoff * (-a * cutoff ** 2).exp() / floor
    core_separation = (cutoff_in_rows - 10) * sd
    exterior_rows = (
        exterior_density * (arb.pi() / b).sqrt()
        + sum(size for _, _, size in core) * (-b * core_separation ** 2).exp()
    )
    row_maximum = max_upper(row_maximum, exterior_rows)
    norm = row_maximum / (1 - q ** 2)

    slope = (norm / (arb(1).exp() * r0 * (q / right).log())).upper()
    if not slope < 174:
        raise ValueError(f"The directed relative slope bound failed: {slope}")
    return slope


def main():
    ctx.prec = 100
    slope = profile_slope_bound()
    step = Fraction(1, 700_000)
    if not 174 * step < Fraction(1, 4000):
        raise ValueError("The step exhausts the endpoint reserve")
    print("Fixed .786 normalized slope <", slope, "on [.786,.788].")
    print("Right step", step, "leaves reserve", Fraction(1, 4000)-174*step)


if __name__ == "__main__":
    main()
