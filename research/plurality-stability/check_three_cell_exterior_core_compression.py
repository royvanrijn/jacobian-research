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



def check_shallow_transfer_projection():
    lower_rate = exact("0.90")
    upper_rate = exact("0.91")
    radius = exact(19)
    depth = exact("0.0021")
    minimum_mismatch = exact("1e-53")
    sigma = (1 - upper_rate**2).sqrt()
    phi_zero = 1 / (2 * arb.pi()).sqrt()
    root_three = arb(3).sqrt()
    minimum_normal_slope = exact("1.23")
    eta = exact("0.0427")

    assert (3 * lower_rate * phi_zero / (2 * (1 - lower_rate**2).sqrt())
            > minimum_normal_slope)
    assert 2 * upper_rate * phi_zero / sigma < exact("1.8")
    assert (1 - upper_rate) * (3 * upper_rate - 1) / (4 * upper_rate) > eta
    assert (phi_zero * (1 - lower_rate) * (3 * upper_rate - 1) / (2 * sigma)
            < 1)
    assert 3 * phi_zero / 2 > exact("0.5")
    assert phi_zero**2 * arb(-2).exp() > exact(Fraction(1, 60))
    assert 2 * phi_zero / sigma < 2

    zeta = (radius + depth / root_three) * depth / root_three
    minimum_gap_ratio = (-upper_rate**2 * depth**2 / (2 * sigma**2)).exp()
    minimum_gap_ratio *= (1 - upper_rate**2 * depth
                          / (arb.pi() * sigma**2 * root_three * minimum_normal_slope))
    assert minimum_normal_slope * minimum_gap_ratio > exact("1.2")
    assert root_three * minimum_normal_slope * minimum_gap_ratio > 2
    assert minimum_normal_slope * minimum_gap_ratio / (12 * phi_zero) > exact("0.25")
    assert radius + 1 / radius + 4 < 25
    maximum_surface_energy = 2 * zeta.exp() / minimum_gap_ratio

    normal_feature = ((upper_rate * depth**2 / (1 + upper_rate)).exp() / sigma).sqrt()
    normal_derivative = (upper_rate / sigma**2
                         + (upper_rate * depth / (1 + upper_rate))**2).sqrt()
    tangent_derivative = (1 / (arb(1).exp() * (-upper_rate.log()))).sqrt()
    projection_error = normal_feature * (normal_derivative + tangent_derivative / root_three)
    projection_error *= depth * (
        3 * zeta.exp() * phi_zero / (minimum_normal_slope * minimum_gap_ratio)).sqrt()

    tail_mass = (-radius**2 / 2).exp()
    assert tail_mass < minimum_mismatch / 2
    tail_relative_to_root_loss = 2 * tail_mass / (minimum_mismatch - tail_mass)
    balance_error = 100 * tail_relative_to_root_loss
    epsilon = exact(Fraction(1, 800))
    outer_coefficient = 2 - (1 + 1 / epsilon) * exterior_coefficient(
        upper_rate, radius, exact("0.4"), exact("1.45"), exact("0.49"))
    assert outer_coefficient > exact("0.55")
    print(f"Shallow core projection error coefficient: {projection_error}")
    shallow_mismatch_cap = 6 * phi_zero * depth + tail_mass
    assert shallow_mismatch_cap < exact("0.0051")
    for mismatch, bound in (("1.5e-5", "1.997"), ("0.0051", "1.999")):
        rotation_error = exact("0.5") * exact(mismatch).sqrt() + 25 * tail_relative_to_root_loss
        norm = ((1 - eta) * (maximum_surface_energy.sqrt() + balance_error)**2
                + 2 * rotation_error**2).sqrt() + balance_error + projection_error
        core_coefficient = (1 + epsilon) * norm**2
        assert core_coefficient < exact(bound)
        print(f"Shallow core coefficient for D <= {mismatch}: {core_coefficient}")
    print(f"Remaining exterior margin behind R={radius}: {outer_coefficient}")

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

    check_shallow_transfer_projection()


if __name__ == "__main__":
    main()
