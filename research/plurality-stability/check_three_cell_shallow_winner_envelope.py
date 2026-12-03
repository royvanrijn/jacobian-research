"""Directed shell induction for the depth of transfers in nearby score winners."""

from fractions import Fraction

from flint import arb, ctx

from check_three_cell_exterior_core_compression import exact


def shell_caps(rate_lo, rate_hi, step, radius_end, depth, mismatch, price):
    """Bound the shallow-transfer widths on one correlation slab."""
    ctx.prec = 160
    a, b = exact(rate_lo), exact(rate_hi)
    h, delta, D = exact(depth), exact(step), exact(mismatch)
    sigma_a, sigma_b = (1 - a*a).sqrt(), (1 - b*b).sqrt()
    phi_zero = 1 / (2 * arb.pi()).sqrt()
    root_two = arb(2).sqrt()
    root_three = arb(3).sqrt()
    assert b * (10 + delta) < 10

    def tail(x):
        return (x / root_two).erfc() / 2

    panel_count = 128
    panel_end = [arb(6*k) / panel_count for k in range(panel_count + 1)]
    normal_tails = [2 * tail(y) for y in panel_end]
    transverse = [(y*y, normal_tails[k-1] - normal_tails[k])
                  for k, y in enumerate(panel_end) if k]

    def outward(radius):
        center = b * (radius + delta)
        total = normal_tails[-1]
        for u2, weight in transverse:
            cut = (radius*radius - sigma_a*sigma_a*u2).sqrt()
            total += weight * (tail((cut-center)/sigma_a) + tail((cut+center)/sigma_a))
        return total

    radius_start = arb(10)
    z_star = (radius_start**2 - exact("0.25")**2).sqrt()
    near_probability = 1 - tail(a * z_star / sigma_a)
    wide_z = (radius_start**2 - exact("1.5")**2).sqrt()
    assert (1-tail(a*wide_z/sigma_a)) * (1-2*tail(a/4/sigma_a)) > exact("0.3")
    assert exact("0.5") - 2*tail(3*a/(2*sigma_a)) > exact("0.3")
    assert price*D + 12*h*phi_zero/sigma_b + 2*outward(radius_start) < exact("0.3")
    slope = a - exact("0.0001")
    assert a * near_probability * (-b*b*h*h/(2*sigma_b*sigma_b)).exp() > slope
    assert (exact("0.5") - tail(2*a*h/sigma_a))/2 > exact("0.8")*h

    def pointwise(radius):
        return D * (price + (radius**2 / 2).exp()/(sigma_b*sigma_b)) / exact("0.8")

    denominator = 10**17

    def round_up(x):
        return Fraction(int((x.upper() * denominator).upper().ceil().unique_fmpz()), denominator)

    initial = round_up(pointwise(radius_start))
    assert initial < depth
    last_width = initial
    increases = []
    normalized_price = price*D*sigma_a/(2*phi_zero)
    shell_count = (Fraction(radius_end) - 10) / step
    assert shell_count.denominator == 1

    for j in range(int(shell_count)):
        R = 10 + j*step
        S = R+step
        estimate = pointwise(exact(S))
        if estimate > h/32:
            mean = rate_hi*S
            inward = exact(initial)
            for threshold, change in increases:
                diff = mean - threshold
                scale = sigma_b if diff >= 0 else sigma_a
                inward += exact(change) * tail(-exact(diff) / scale)
            cross = tail((a * (exact(R)**2 - exact("0.25")**2).sqrt()
                          - 2*h/root_three) / sigma_a)
            recursion = (inward + sigma_a/phi_zero*(outward(exact(R)) + cross)
                         + normalized_price) / slope
            if recursion.upper() < estimate.upper():
                estimate = recursion
        width = max(last_width, round_up(estimate))
        if width >= depth:
            raise ValueError(f"Depth cap failed on rate slab {rate_lo}, {rate_hi}, shell {R}")
        if width > last_width:
            increases.append((R - 2*depth, width-last_width))
            last_width = width
    print(f"Rates [{rate_lo},{rate_hi}] through radius {radius_end}: {float(last_width):.9f}")
    return last_width


def check_band(rate_start, rate_end, division, geometry, depth, mismatch, price, limit):
    caps = []
    for lo in range(rate_start, rate_end, division):
        hi = min(lo + division, rate_end)
        caps.append(shell_caps(Fraction(lo, 1000), Fraction(hi, 1000),
                               geometry[0], geometry[1], Fraction(depth),
                               Fraction(mismatch), price))
    maximum = max(caps)
    assert maximum < Fraction(limit)
    print(f"Maximum directed cap on [{rate_start/1000},{rate_end/1000}]: {float(maximum):.9f}")


def main():
    check_band(900, 910, 1, (Fraction(1, 40), 19), "0.005", "1e-42", 16, "0.00499")
    check_band(910, 950, 2, (Fraction(1, 20), 31), "0.0021", "1e-98", 26, "0.00209")


if __name__ == "__main__":
    main()
