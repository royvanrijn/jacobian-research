"""Certify rejection of a balanced four-ring family by a three-point cut."""
from flint import arb, ctx

ctx.prec = 100
SQRT_TWO = arb(2).sqrt()
PI = arb.pi()
RING_LIMITS = [arb(0), 2 * (arb(4) / 3).log(), 2 * arb(2).log(), 2 * arb(4).log(), None]


def radial_cells():
    cells = []
    for i in range(120):
        lo, hi = arb(i) / 50, arb(i + 1) / 50
        for j, (a, b) in enumerate(zip(RING_LIMITS, RING_LIMITS[1:])):
            if (j == 0 or lo ** 2 >= a) and (b is None or hi ** 2 <= b):
                prob = (-lo ** 2 / 2).exp() - (-hi ** 2 / 2).exp()
                cells.append((lo, hi, j % 2, prob))
    return cells


def half_gaussian_cells():
    return [
        (arb(j) / 40, arb(j + 1) / 40,
         (arb(j + 1) / (40 * SQRT_TWO)).erf() - (arb(j) / (40 * SQRT_TWO)).erf())
        for j in range(100)
    ]


def simplex_disagreement(r):
    return arb(2) / 3 - 3 / (4 * PI ** 2) * ((-r).acos() ** 2 - (r / 2).acos() ** 2)


def square_range(lo, hi):
    minimum = lo ** 2 if lo >= 0 else hi ** 2 if hi <= 0 else arb(0)
    maximum = max((lo ** 2).upper(), (hi ** 2).upper())
    return minimum, maximum


def lower_probability(r_lo, r_hi, radial, lateral):
    d_lo, d_hi = 1 - r_hi ** 2, 1 - r_lo ** 2
    s_lo, s_hi = d_lo.sqrt(), d_hi.sqrt()
    total = arb(0)
    for t_lo, t_hi, flag, mass_t in radial:
        forward = [
            (r_lo * t_lo + s_lo * w_lo, r_hi * t_hi + s_hi * w_hi)
            for w_lo, w_hi, _ in lateral
        ]
        for (u_lo, u_hi), (w_lo, w_hi, mass_w) in zip(forward, lateral):
            a, b = square_range(u_lo, u_hi)
            c, d = square_range(r_lo * t_lo - s_hi * w_hi, r_hi * t_hi - s_lo * w_lo)
            desired = range(1 - flag, 4, 2)
            for j in desired:
                for k in desired:
                    # For both endpoint squares, find a common interval of normal squares
                    # that guarantees membership in the selected radial strips.
                    z_lo = max(arb(0), ((RING_LIMITS[j] - a) / d_lo).upper(),
                               ((RING_LIMITS[k] - c) / d_lo).upper())
                    highs = [arb(36)]
                    if RING_LIMITS[j+1] is not None:
                        highs.append(((RING_LIMITS[j+1] - b) / d_hi).lower())
                    if RING_LIMITS[k+1] is not None:
                        highs.append(((RING_LIMITS[k+1] - d) / d_hi).lower())
                    z_hi = min(highs)
                    if z_hi > z_lo:
                        mass_z = ((z_hi / 2).sqrt().erf() - (z_lo / 2).sqrt().erf())
                        total += mass_t * mass_w * mass_z
    return total


def certify():
    for rate, upper_bound in [(arb(9) / 10, arb(14) / 1000),
                              (arb(19) / 20, arb(7) / 1000)]:
        slack = 2 * simplex_disagreement(rate) - simplex_disagreement(2 * rate ** 2 - 1)
        assert slack < upper_bound

    radial = radial_cells()
    lateral = half_gaussian_cells()
    min_gap = arb(1)
    for i in range(352, 384):
        r_lo, r_hi = arb(i) / 400, arb(i+1) / 400
        assert 2 * r_hi ** 2 - 1 < arb(22) / 25
        slack_upper = 2 * simplex_disagreement(r_lo) - simplex_disagreement(2 * r_hi ** 2 - 1)
        probability = lower_probability(r_lo, r_hi, radial, lateral)
        gap = arb(2) / 3 * probability - slack_upper
        assert gap > arb(1) / 25, (i, gap)
        if gap < min_gap:
            min_gap = gap
    print("Certified 32 slabs on [22/25, 24/25] with margin > 1/25")
    print("Smallest enclosure margin:", min_gap)


if __name__ == '__main__':
    certify()
