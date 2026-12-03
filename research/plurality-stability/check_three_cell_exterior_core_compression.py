"""Directed constants for the relative exterior and core comparison."""

from fractions import Fraction

from flint import arb, ctx


def exact(value):
    ratio = Fraction(value)
    return arb(ratio.numerator) / ratio.denominator


def normal_cdf(value):
    return (-value / arb(2).sqrt()).erfc() / 2


def exterior_coefficient(upper_rate, radius, thin_depth, thin_slope, deep_gap):
    normal_variance = (1 - upper_rate**2) / upper_rate
    thin = 6 * (thin_depth**2 / 4).exp()
    thin /= thin_slope * (2 * arb.pi() * normal_variance).sqrt()
    deep = 2 / deep_gap
    discount = (-(1 - upper_rate) * radius**2 / (2 * (1 + upper_rate))).exp()
    return (thin + deep) * discount / exact("0.90")


def check_shallow_transfer_projection(
        upper_rate, radius, depth, entrance, epsilon, eta, thick_share,
        shallow_coefficient, sparse_coefficient, exterior_margin):
    lower_rate = exact("0.90")
    sigma = (1 - upper_rate**2).sqrt()
    sigma_lower_rate = (1 - lower_rate**2).sqrt()
    phi_zero = 1 / (2 * arb.pi()).sqrt()
    root_three = arb(3).sqrt()
    minimum_normal_slope = exact("1.23")

    assert 3 * lower_rate * phi_zero / (2 * sigma_lower_rate) > minimum_normal_slope
    assert 2 * upper_rate * phi_zero / sigma < exact("2.5")
    assert (1 - upper_rate) * (3 * upper_rate - 1) / (4 * upper_rate) > eta
    assert phi_zero * (1 - lower_rate) * (3 * upper_rate - 1) / (2 * sigma) < 1
    assert 3 * phi_zero / 2 > exact("0.5")
    assert phi_zero**2 * arb(-2).exp() > exact(Fraction(1, 60))
    assert 2 * phi_zero / sigma < 3

    density_bound = (depth / (2 * root_three) + depth**2 / 6).exp()
    density_bound /= 1 - depth / (2 * root_three)
    minimum_gap_ratio = (-upper_rate**2 * depth**2 / (2 * sigma**2)).exp()
    minimum_gap_ratio *= (1 - upper_rate**2 * depth
                          / (arb.pi() * sigma**2 * root_three * minimum_normal_slope))
    assert root_three * minimum_normal_slope * minimum_gap_ratio > 2
    assert minimum_normal_slope * minimum_gap_ratio > exact("0.8")
    assert exact("0.8") / (12 * phi_zero) > exact(Fraction(1, 6))
    maximum_surface_energy = 2 * density_bound / minimum_gap_ratio

    normal_feature = ((upper_rate * depth**2 / (1 + upper_rate)).exp() / sigma).sqrt()
    mixed_log_derivative = upper_rate / sigma**2
    diagonal_log_slope = upper_rate * depth / (1 + upper_rate)
    normal_derivative = normal_feature * (mixed_log_derivative + diagonal_log_slope**2).sqrt()
    normal_second_derivative = normal_feature * (
        diagonal_log_slope**4 + 6 * mixed_log_derivative * diagonal_log_slope**2
        + 3 * mixed_log_derivative**2).sqrt()
    tangent_derivative = (1 / (arb(1).exp() * (-upper_rate.log()))).sqrt() / root_three
    odd_error = normal_derivative * (1 + depth * tangent_derivative)
    even_error = depth * normal_second_derivative + normal_feature * tangent_derivative
    projection_error = depth * (odd_error**2 + even_error**2).sqrt()
    projection_error *= (
        3 * density_bound * phi_zero / (minimum_normal_slope * minimum_gap_ratio)).sqrt()

    sparse_mismatch = exact("1.5e-5")
    deep_score_floor = exact("0.8") * depth
    reflected_gap = (normal_cdf(2 * lower_rate * depth / sigma_lower_rate) - exact("0.5")) / 2
    assert reflected_gap > deep_score_floor
    assert sparse_mismatch < phi_zero * depth
    tail_mass = (-radius**2 / 2).exp()
    assert tail_mass < entrance / 2
    tail_to_root_loss = arb(6).sqrt() * tail_mass / (entrance - tail_mass)
    outer_coefficient = 2 - (1 + 1 / epsilon) * exterior_coefficient(
        upper_rate, radius, exact("0.4"), exact("1.45"), exact("0.49"))
    assert outer_coefficient > exterior_margin

    shallow_mismatch = 6 * phi_zero * depth + tail_mass
    rows = (("Shallow", shallow_mismatch, arb(0), shallow_coefficient),
            ("Sparse thick regret", sparse_mismatch, thick_share, sparse_coefficient))
    for label, mismatch, share, bound in rows:
        thick_to_root_loss = share * mismatch.sqrt() / deep_score_floor
        balance_error = 100 * (tail_to_root_loss + thick_to_root_loss)
        rotation_error = mismatch.sqrt() / 2
        rotation_error += (radius + 1 / radius + 4) * tail_to_root_loss
        rotation_error += (radius + 4) * thick_to_root_loss
        thick_error = (2 * share / deep_score_floor).sqrt()
        norm = ((1 - eta) * (maximum_surface_energy.sqrt() + balance_error)**2
                + 2 * rotation_error**2).sqrt() + balance_error + projection_error + thick_error
        core_coefficient = (1 + epsilon) * norm**2
        assert core_coefficient < bound
        print(f"{label} coefficient for r <= {upper_rate}, depth {depth}: {core_coefficient}")
    print(f"Exterior margin behind radius {radius}: {outer_coefficient}")

def main():
    ctx.prec = 128
    lower_rate = exact("0.9")
    thin_depth = exact("0.4")
    thin_slope = exact("1.45")
    deep_gap = exact("0.49")
    snr = lower_rate / (1 - lower_rate**2).sqrt()
    near_arm = exact("0.99") * (2 * normal_cdf(thin_depth * snr) - 1)
    if not (normal_cdf(3 * snr) > exact("0.99")
            and near_arm > thin_slope * thin_depth
            and near_arm > deep_gap
            and 2 * normal_cdf(exact("1.5") * snr) - exact("1.5") > deep_gap):
        raise ValueError("The simplex score gap bounds did not verify.")

    epsilon = exact(Fraction(1, 20000))
    if not (2 / (1 + epsilon) - exact("0.0001") > exact("1.9998")
            and 2 / (1 + epsilon) - exact("0.1") > exact("1.8999")):
        raise ValueError("The compressed core coefficients did not verify.")

    bands = (
        ("0.91", "8", "1.977", "22.5", "0.82", "1e-53"),
        ("0.95", "12", "1.657", "31", "1.06", "1e-108"),
    )
    for upper_rate, pure_radius, pure_upper, core_radius, bound, local_entrance in bands:
        args = (thin_depth, thin_slope, deep_gap)
        rho = exact(upper_rate)
        pure = exterior_coefficient(rho, exact(pure_radius), *args)
        core = exterior_coefficient(rho, exact(core_radius), *args)
        margin = 2 - (1 + 1 / epsilon) * core
        gaussian_tail = (-exact(core_radius)**2 / 2).exp()
        if not (pure < exact(pure_upper) < 2 and margin > exact(bound)
                and gaussian_tail < exact(local_entrance) / 2):
            raise ValueError(f"The exterior or core margin failed on [0.9,{upper_rate}].")
        print(f"[0.9,{upper_rate}] pure exterior coefficient at R={pure_radius}: {pure}")
        print(f"[0.9,{upper_rate}] exterior margin behind core R={core_radius}: {margin}")

    for parameters in (
        ("0.91", "19", "0.005", "1e-53", "1/800", "0.0427", "3e-8", "1.992", "1.997", "0.55"),
        ("0.95", "31", "0.0021", "1e-108", "1/20000", "0.02426", "5e-10", "1.999", "1.999", "1.06"),
    ):
        check_shallow_transfer_projection(*map(exact, parameters))


if __name__ == "__main__":
    main()
