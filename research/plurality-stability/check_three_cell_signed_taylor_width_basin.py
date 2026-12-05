"""Directed multi-exponential comparison for a finite pointwise-width basin."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q

from flint import arb, arb_mat, arb_poly, ctx

from check_three_cell_high_aligned_hermite import gram, hermite_polynomials, identity
from check_three_cell_radial_angular_prices import enclose, positive_pivots


PRECISION = 680


def mean_cosine(angle, shift):
    return 2 * (
        (1 - shift.cos()) * angle.cos() + (shift.sin() - shift) * angle.sin()
    ) / shift**2


def fixed_mixture(delta):
    angle = 2 * arb.pi() / 3
    shift = 2 * arb.pi() * enclose(delta)
    c = mean_cosine(arb(0), shift)
    right = (angle - shift).cos()
    left = (angle + shift / 2).cos()
    middle = arb(-1) / 2
    assert 0 < shift < arb.pi() / 3 and -c < left < middle < right < c
    right_weight = (mean_cosine(angle, -shift) - middle) / (right - middle) * 2 / 3
    left_weight = (middle - mean_cosine(angle, shift / 2)) / (middle - left) / 3
    center_weight = 1 - right_weight - left_weight
    assert min(right_weight, center_weight, left_weight) > 0 and not right.contains(0)
    return c, [(left_weight, -left), (center_weight, -middle), (right_weight, -right)]


def mixture_row(rate, c, terms, mesh):
    scale = rate / (1 - (rate * c)**2).sqrt()
    rows = []
    for j in range(3 * mesh + 1):
        left = arb(j) / mesh
        s = scale * left
        correction = sum(
            weight * b * (-(c*c - b*b) * s*s).exp() * (b*s).erfc()
            for weight, b in terms
        )
        lower = (c * (-c*s).erfc() + correction).lower()
        assert lower > 0
        rows.append((left, 1 / lower))
    return rows


def mixture_transport(lo, hi, c, terms):
    lo_d, hi_d = 1 - (lo*c)**2, 1 - (hi*c)**2
    row_floor = c + sum(weight * b for weight, b in terms)
    row_ceiling = 2*c + sum(weight * b for weight, b in terms if b > 0)
    base_decay = (1 + (lo*c)**2) / (2 * lo_d)
    intercept = max(
        abs(lo*c*c / lo_d - 1/lo).upper(), abs(hi*c*c / hi_d - 1/hi).upper()
    )
    scale = 2 / (lo * (arb.pi() * hi_d).sqrt() * row_floor)
    reflected_error = arb(0)
    for weight, b in terms:
        decay = base_decay if b > 0 else base_decay - (-b) * hi / hi_d
        assert decay > 0
        coefficient = (2*hi*c*c + abs(b) * (1 + (hi*c)**2)) / hi_d**2
        moment = (
            intercept**2 / (2*decay)
            + 2 * intercept * coefficient / (2*decay)**2
            + 2 * coefficient**2 / (2*decay)**3
        )
        reflected_error += weight * (hi-lo) * scale * (arb.pi() * moment / 4).sqrt()
    left_balance = 2 * (1 - lo*lo) / lo_d - 1
    right_balance = 2 * (1 - hi*hi) / hi_d - 1
    assert right_balance > 0
    fourth_moment = (arb(5)/2).gamma() / (2 * right_balance**(arb(5)/2))
    distance = (left_balance-right_balance) * (fourth_moment / (4*row_floor)).sqrt()
    norm = (arb.pi().sqrt() / (2 * row_ceiling * left_balance.sqrt())).sqrt()
    balance_error = 8 * distance / (lo * row_floor * norm)
    return reflected_error + balance_error, left_balance / 2


def verify_mixture(job):
    left, right, delta, degree, reflected, mesh, cap = job
    ctx.prec = PRECISION
    lo, hi = map(enclose, (left, right))
    c, terms = fixed_mixture(delta)
    row_floor = c + sum(weight * b for weight, b in terms)
    d = 1 - (lo*c)**2
    if left == right:
        error, balance_decay = arb(0), (2 * (1 - lo*lo) / d - 1) / 2
    else:
        error, balance_decay = mixture_transport(lo, hi, c, terms)
    assert balance_decay > 0
    positive = hermite_polynomials(
        arb(1), [(2/lo * (hi*c)**j).sqrt() for j in range(degree + 1)]
    )
    blocks = [(positive, arb(1)/2)]
    for weight, b in terms:
        scale = (1 - (lo*b)**2) / d
        decay = scale/2 + (c*c - b*b) * lo*lo / (2*d)
        cross = hermite_polynomials(
            scale, [(2 * weight / lo * (lo*abs(b))**j).sqrt() for j in range(reflected + 1)]
        )
        blocks.append((cross, decay))
    rows = mixture_row(lo, c, terms, mesh)
    balance = [arb_poly([1])]
    norm = gram(balance, balance, 2 * balance_decay, rows)[0, 0]
    assert norm > 0
    mass = [gram(poly, balance, decay + balance_decay, rows) for poly, decay in blocks]
    pair = {}
    for i, (polys_a, decay_a) in enumerate(blocks):
        for j in range(i + 1):
            polys_b, decay_b = blocks[j]
            pair[i, j] = (
                gram(polys_a, polys_b, decay_a + decay_b, rows)
                - mass[i] * mass[j].transpose() / norm
            )

    def entry(a, b):
        i, p = a
        j, q = b
        return pair[i, j][p, q] if i >= j else pair[j, i][q, p]

    plus = [(0, j) for j in range(len(positive))]
    minus = []
    for i, (_, b) in enumerate(terms, 1):
        for j in range(reflected + 1):
            target = minus if b > 0 and j % 2 else plus
            target.append((i, j))
    G = arb_mat([[entry(a, b) for b in plus] for a in plus])
    H = arb_mat([[entry(a, b) for b in minus] for a in minus])
    V = arb_mat([[entry(a, b) for b in minus] for a in plus])
    reflected_tail = sum(weight * (lo*abs(b))**(reflected + 1) for weight, b in terms)
    tail = 2 / (lo * row_floor) * ((hi*c)**(degree + 1) + reflected_tail)
    bound = enclose(cap) - (error + tail).upper()
    assert bound > 0
    negative = identity(len(minus), bound) + H
    negative_pivot = positive_pivots(negative)
    try:
        positive_pivot = positive_pivots(
            identity(len(plus), bound) - G + V * negative.inv() * V.transpose()
        )
    except AssertionError as failed_pivot:
        raise AssertionError(str((job, failed_pivot, error, tail))) from None
    assert positive_pivot > arb(1)/1000 and negative_pivot > arb(9)/10
    return float(positive_pivot), float(error.upper()), float(tail.upper()), float(negative_pivot)


def slab_jobs():
    start, stop, step = Q(".892"), Q(".920"), Q(".0005")
    count = (stop - start) / step
    assert count.denominator == 1
    cap = Q(".999")
    return [
        (start + j * step, start + (j + 1) * step, Q(".08"), 106, 18, 48, cap)
        for j in range(count.numerator)
    ]


def point_jobs():
    return [
        (Q(rate), Q(rate), Q(width), 144, 18, 96, Q(".999"))
        for rate, width in ((".92", ".10"), (".95", ".04"))
    ]


def report(jobs, results):
    start, _, width, _, _, _, cap = jobs[0]
    stop = jobs[-1][1]
    print(
        "Rate interval", start, stop, "width cap", width, "slabs", len(results),
        "relative operator upper bound", cap,
        "minimum positive/negative pivots",
        min(result[0] for result in results), min(result[3] for result in results),
        "maximum transport and tail",
        max(result[1] for result in results), max(result[2] for result in results),
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    band = slab_jobs()
    if args.workers == 1:
        results = list(map(verify_mixture, band))
    else:
        with ProcessPoolExecutor(args.workers) as pool:
            results = list(pool.map(verify_mixture, band))
    report(band, results)
    for job in point_jobs():
        report([job], [verify_mixture(job)])


if __name__ == "__main__":
    main()
