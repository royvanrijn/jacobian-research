"""Directed angular and score constants for the dilation-to-basin comparison."""

from flint import arb, ctx


def angular_kernel(rate, cosine):
    argument = rate * cosine
    variance = 1 - argument * argument
    return (1 - rate * rate) * (
        1 / variance
        + argument * (-argument).acos() / (variance * variance.sqrt())
    )


def check_angular_row(pi, quota_radius):
    bands = 128
    panels = 2048
    quota = arb(1) / 3
    maximum_angle = 2 * pi * (quota + quota_radius)
    angle = 2 * pi * (quota + arb(0, quota_radius))
    denominator = 1 + 2 * (angle * angle.sin() + angle.cos() - 1) / angle**2
    assert denominator > 1

    weights = [
        ((maximum_angle * arb(index + 1) / panels).cos(),
         arb(2 * index + 1) / panels**2)
        for index in range(panels)
    ]
    lower_diagnostic = 1.0
    for index in range(bands):
        left = arb(9) / 10 + arb(index) / (100 * bands)
        right = left + arb(1) / (100 * bands)
        rate = left.union(right)
        numerator = sum(weight * angular_kernel(rate, cosine)
                        for cosine, weight in weights) - angular_kernel(rate, -1)
        ratio = numerator / denominator
        assert ratio > arb(201) / 500, (index, ratio)
        lower_diagnostic = min(lower_diagnostic, float(ratio.lower()))
    print(f"Angular extraction lower bound {lower_diagnostic:.10f}")


def check_basin_entry(pi, quota_radius):
    def density(value):
        return (-value**2 / 2).exp() / (2 * pi).sqrt()

    def cdf(value):
        return (1 + (value / arb(2).sqrt()).erf()) / 2

    rate_lower, rate_upper = arb(".90"), arb(".91")
    h_lower = (1 - rate_upper**2).sqrt()
    h_upper = (1 - rate_lower**2).sqrt()
    slope_lower = rate_lower / h_upper
    slope_upper = rate_upper / h_lower
    price_bound = 5 * rate_lower.acos() / (4 * pi) - (1 - rate_upper) / 2
    kernel_supremum = arb(".5").exp() / h_lower**2
    assert price_bound < arb(".14")
    assert kernel_supremum < arb("9.6")

    distance_limit = arb(77) / 2000
    normal_window = arb(9) / 25
    tangent_window = (1 - normal_window**2).sqrt()
    spectator_tail = 1 - cdf(slope_lower * tangent_window)
    assert spectator_tail + arb("9.6") * distance_limit / 2 < arb(1) / 4
    outside_gain = (
        2 * cdf(slope_lower * normal_window)
        + cdf(slope_lower * arb(3).sqrt() / 2) - 2
    )
    assert outside_gain > price_bound + kernel_supremum * distance_limit
    assert slope_upper * normal_window < 1
    reference_derivative = (
        2 * tangent_window * slope_lower * density(slope_lower * normal_window)
        * cdf(slope_lower * tangent_window)
        - normal_window * slope_upper * density(slope_lower * tangent_window)
    )
    derivative_margin = reference_derivative - 2 * distance_limit / h_lower**3
    assert derivative_margin > arb(1) / 250

    dilation_cap = arb(23) / 10**10
    assert (dilation_cap / rate_lower).sqrt() / (2 * arb(2).log()) < quota_radius
    quota = arb(1) / 3 + arb(0, quota_radius)
    assert (pi * quota).sin()**2 > arb(".7498")
    assert arb(".7498") * (1 - (pi * (arb(1)/3 + quota_radius))**2 / 12) > arb(".67")
    bound = 3 * pi / 100
    assert 2 * arb(".7498") * (1 - bound**2 / 2) * (1 - bound**2 / 12) > arb("1.49")
    angle_budget = 3 * (2 * quota_radius + arb(".38") * quota_radius**2) / arb(".402")
    assert (angle_budget / arb(".67")).sqrt() < arb(3) / 100
    coarse_distance = 2 * quota_radius + 2 * (angle_budget / arb("1.49")).sqrt()
    assert coarse_distance < distance_limit
    final_distance = 2 * (dilation_cap / rate_lower).sqrt()
    assert final_distance < arb(".000102") < arb(4) / 10**4
    print("Distance before the three-arc trace:", coarse_distance)
    print("Radius-one score derivative margin:", derivative_margin)
    print("Distance at entry to the strict basin:", final_distance)


if __name__ == "__main__":
    ctx.prec = 100
    pi = arb.pi()
    quota_radius = arb(1) / 27400
    check_angular_row(pi, quota_radius)
    check_basin_entry(pi, quota_radius)
