"""Directed missing-annulus pressure for the three-cell aligned-arc bound."""

from fractions import Fraction
from math import comb, factorial

from flint import arb, arb_mat, ctx

from check_three_cell_weighted_dv6_local_basin import enclose, moments, tail_bound


WIDTH_MESH = 288
DEGREE = 56
RADIAL_DEGREE = 24
CELL_SCALE = 64
WIDTH_CUT = Fraction(3, 50)
VARIANCE_FRACTION = Fraction(9, 10)


def binomial_weights():
    return [
        [(m, Fraction(comb(n, (n - m) // 2), 2**(n - 1)))
         for m in range(1 + (n % 2 == 0), n + 1, 2)]
        for n in range(1, DEGREE + 1)
    ]


def width_grid():
    M = WIDTH_MESH
    diagonal, variance = [], []
    for m in range(1, DEGREE + 1):
        angle = m * arb.pi()
        ref = (angle / 3).sin() / angle
        for k in range(M + 1):
            val = (angle * k / M).sin() / angle
            diagonal.append(ref**2 - val**2)
            variance.append((val - ref)**2)
    triples = []
    for i in range(M // 3 + 1):
        for j in range(i, (M - i) // 2 + 1):
            k = M - i - j
            norm_squared = Fraction(
                sum((v - M // 3)**2 for v in (i, j, k)), M**2
            )
            if norm_squared >= (WIDTH_CUT - Fraction(2, M))**2:
                triples.append((i, j, k, 1 / enclose(norm_squared)))
    return arb_mat(2 * DEGREE, M + 1, diagonal + variance), triples


def lower_normalized_row(
    left, right, near_origin, kappa_lo, kappa_hi, gamma_scales,
    middle_mass, angular_patterns, grid_values, triples,
):
    diagonal = [arb(0) for _ in range(DEGREE)]
    angular = [arb(0) for _ in range(DEGREE)]
    shift = int(near_origin)
    x_lo, x_hi = kappa_lo * left**2, kappa_hi * right**2
    for n, pattern in enumerate(angular_patterns, start=1):
        def radial_weight(x):
            power = n - shift
            monomial = arb(1) if power == 0 else x.sqrt()**power
            return (-x).exp()*monomial
        scale=gamma_scales[n-1] * (kappa_lo.sqrt() if near_origin else 1)
        coefficient=(scale*min(radial_weight(x_lo).lower(),radial_weight(x_hi).lower())).lower()
        variance = (coefficient * middle_mass[n - 1]).lower()
        for m, q in pattern:
            diagonal[m - 1] += coefficient * enclose(q)
            angular[m - 1] += variance * enclose(q)
    # Exact upper second derivative of the arc square is two. The square
    # of its departure has upper second derivative at most six.
    width_error = (arb(3) * (2 * sum(diagonal) + 6 * sum(angular)) / (8 * WIDTH_MESH**2)).upper()
    nodes = arb_mat(1, 2 * DEGREE, diagonal + angular) * grid_values
    scalar = [nodes[0, k].lower() for k in range(WIDTH_MESH + 1)]
    large_width = min(
        ((scalar[i] + scalar[j] + scalar[k] - width_error) * inverse).lower()
        for i, j, k, inverse in triples
    )
    if near_origin:
        zero_harm = kappa_lo * left * (-x_hi).exp()
        zero_harm = max(zero_harm.lower(), ((1 - (-x_lo).exp()) / right).lower())
    else:
        zero_harm = 1 - (-x_lo).exp()
    arc_linear = (
        (arb.pi() * kappa_lo).sqrt() / 2 * (1 if near_origin else left)
        * (-3 * x_hi / 4).exp() * ((x_hi.sqrt()) / 2).erfc()
    )
    delta = enclose(WIDTH_CUT)
    arc_loss = (
        2 * arb.pi() / 3 * (arb.pi() * kappa_hi).sqrt()
        * (1 if near_origin else right) * (-x_lo).exp() * delta
    )
    small_width = zero_harm + arc_linear - arc_loss
    for m, coefficient in enumerate(angular, start=1):
        loss = (
            (m * arb.pi())**2 * delta**2 / 3
            if m % 3 == 0 else m * arb.pi() * delta / 2
        )
        small_width += coefficient * (enclose(1 if m % 3 == 0 else Fraction(1, 4)) - loss)
    row = min(large_width, small_width.lower())
    if x_lo >= 6:
        assert not near_origin
        row = max(row, (1 - tail_bound(x_lo)).lower())
    assert row > 0, (left, right, row)
    return row


def radial_cells(r_lo, r_hi, a, b, patterns, grid_values, triples):
    d_hi, d_lo = 1 - r_hi**2, 1 - r_lo**2
    kappa_lo, kappa_hi = r_lo**2 / d_lo, r_hi**2 / d_hi
    coefficients, masses = [], []
    for n in range(1, DEGREE + 1):
        shape = 1 + arb(n) / 2
        coefficients.append(arb(2)**n * shape.gamma() / factorial(n))
        mass = (enclose(a) / d_hi).gamma_upper(shape, 1)
        if b is not None:
            mass -= (enclose(b) / d_lo).gamma_upper(shape, 1)
        masses.append(max(arb(0), (enclose(VARIANCE_FRACTION) * mass).lower()))
    core_end = enclose(a).sqrt()
    if b is None:
        intervals = [(arb(0), min(core_end, arb(1)), True)]
        if core_end > 1:
            intervals.append((arb(1), core_end, False))
    else:
        intervals = [(arb(0), core_end, True), (enclose(b).sqrt(), arb(4), False)]
    rows = []
    for start, end, near in intervals:
        count = int(((end - start) * CELL_SCALE).upper().ceil().unique_fmpz())
        for i in range(count):
            left = start + (end - start) * i / count
            right = start + (end - start) * (i + 1) / count
            row = lower_normalized_row(
                left, right, near, kappa_lo, kappa_hi, coefficients, masses,
                patterns, grid_values, triples,
            )
            rows.append((left, right, row, near))
    if b is not None:
        rows.append((arb(4), None, (1 - tail_bound(16 * kappa_lo)).lower(), False))
    return rows


def centered_gram_from_moments(integrals, hi, shift=None):
    functions = [
        [(2 * k, hi**j * arb((-1)**k * comb(j, k)) / factorial(k)) for k in range(j + 1)]
        for j in range(1, RADIAL_DEGREE + 1)
    ]
    mean = [sum(c * integrals[k] for k, c in poly) for poly in functions]
    if shift is None:
        shift = [value / integrals[0] for value in mean]
    midpoint = arb_mat(RADIAL_DEGREE, RADIAL_DEGREE)
    error = arb(0)
    for i, p in enumerate(functions):
        for j, q in enumerate(functions[:i + 1]):
            entry = sum(c * d * integrals[k + l] for k, c in p for l, d in q)
            entry -= shift[i]*mean[j]+shift[j]*mean[i]
            entry += shift[i]*shift[j]*integrals[0]
            midpoint[i,j] = midpoint[j,i] = entry.mid()
            error += (1 if i == j else 2) * entry.rad()**2
    square = midpoint * midpoint
    fourth = square * square
    eighth = fourth * fourth
    sixteen = eighth * eighth
    finite = (sixteen * sixteen).trace()**(arb(1) / 32) + error.sqrt()
    return finite, shift


def centered_gram(rows, hi):
    integrals = [arb(0) for _ in range(4 * RADIAL_DEGREE + 1)]
    for left, right, row, near in rows:
        exponent = int(not near)
        values = moments(arb(1), left, right, 4 * RADIAL_DEGREE + exponent)
        for k in range(len(integrals)):
            integrals[k] += values[k + exponent] / row
    return centered_gram_from_moments(integrals, hi)


def compare(r_lo, r_hi, a, b, eta):
    lo, hi = enclose(r_lo), enclose(r_hi)
    grid_values, triples = width_grid()
    rows = radial_cells(lo, hi, a, b, binomial_weights(), grid_values, triples)
    finite, shift = centered_gram(rows, hi)
    floor = min(row[2] for row in rows)
    d = 1 - hi**2
    epsilon = hi**(2 * RADIAL_DEGREE + 2) * (1 + 1 / d)
    x_upper = hi**2 / d * enclose(b) if b is not None else arb(DEGREE) / 2
    hole_error = (1 / (1 - enclose(VARIANCE_FRACTION)) - 1) * 2 * (
        arb.pi() * x_upper
    ).sqrt()
    missing_left = enclose(a).sqrt()
    missing_right = enclose(b).sqrt() if b is not None else None
    ordinary = moments(arb(1), missing_left, missing_right, 4*RADIAL_DEGREE+1)[1:]
    omitted, _ = centered_gram_from_moments(ordinary, hi, shift=shift)
    mixed = (
        (finite.sqrt() + (omitted*enclose(eta)).sqrt())**2
        + epsilon / floor + (hole_error + epsilon) * enclose(eta)
    )
    return floor, finite, omitted, mixed


def main():
    ctx.prec = 192
    # (name, upper rate, start and end of missing region, rate slab width,
    #  allowed energy fraction, lower row floor, mixed pressure cap).
    cases = (
        ("middle through 4/5", Fraction(4, 5), Fraction(19, 100), Fraction(5, 4),
         Fraction(3, 1000), Fraction(3, 5000), Fraction(815, 1000),
         Fraction(995449, 10**6)),
        ("exterior through 4/5", Fraction(4, 5), Fraction(5, 4), None,
         Fraction(3, 1000), Fraction(13, 20000), Fraction(425, 1000),
         Fraction(981473, 10**6)),
        ("middle through 17/20", Fraction(17, 20), Fraction(19, 100), Fraction(7, 4),
         Fraction(31, 5000), Fraction(1, 2500), Fraction(815, 1000),
         Fraction(989636, 10**6)),
    )
    low = Fraction(197, 250)
    for name, high, a, b, step, eta, row_bound, pressure_bound in cases:
        count = (high - low) / step
        assert count.denominator == 1
        highest = arb(0)
        least = arb(1)
        for i in range(int(count)):
            left = low + i * step
            floor, finite, omitted, mixed = compare(left, left + step, a, b, eta)
            assert floor > enclose(row_bound) and mixed < enclose(pressure_bound)
            highest = max(highest, mixed.upper())
            least = min(least, floor.lower())
            print(name, left, floor, finite, omitted, mixed, flush=True)
        print(name, "summary", least, highest, flush=True)


if __name__ == "__main__":
    main()
