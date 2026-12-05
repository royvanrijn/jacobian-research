"""Directed replay for the complementary-gate Gaussian island exclusion."""
from fractions import Fraction
from flint import arb, ctx

ctx.prec = 100
ONE = arb(1)
PI = arb.pi()
ROOT2 = arb(2).sqrt()
N = 24


def ball(value):
    return arb(value.numerator) / value.denominator


def lower_tail_threshold(p):
    # Tail is decreasing. Every returned lower endpoint is directed.
    left, right = Fraction(0), Fraction(5)
    assert (ONE - (ball(left) / ROOT2).erf()) / 2 > p
    assert (ONE - (ball(right) / ROOT2).erf()) / 2 < p
    for _ in range(32):
        midpoint = (left + right) / 2
        tail = (ONE - (ball(midpoint) / ROOT2).erf()) / 2
        if tail > p:
            left = midpoint
        elif tail < p:
            right = midpoint
        else:
            raise ArithmeticError("unresolved normal-tail comparison")
    return ball(left)


def check_pair_expansion():
    # Order S, B=A_i\\S, A_j, A_k. Coefficients in (alpha, lambda, J_GH).
    original = (0, 0, 1, 2)
    after = ((1, 0, 1, 2), (0, 0, 0, 2))
    gate = (((1, 0, -1), (0, 0, 1)),
            ((0, 0, 1), (0, 1, -1)))
    expected = {
        (0, 0): (0, 0, -2),
        (2, 2): (0, 0, -2),
        (0, 1): (-1, 0, 0),
        (0, 2): (1, 1, -2),
        (1, 2): (0, 1, 0),
    }
    for x in range(4):
        for y in range(4):
            observed = tuple(
                sum(
                    gate[g][h][k]
                    * ((after[g][x] == after[h][y]) - (original[x] == original[y]))
                    for g in range(2)
                    for h in range(2)
                )
                for k in range(3)
            )
            assert observed == expected.get(tuple(sorted((x, y))), (0, 0, 0))
    print("checked all 16 ordered physical type pairs")


def certify():
    mass_intervals = []
    for mass_index in range(1, 200):
        low = arb(mass_index) / 10000
        high = arb(mass_index + 1) / 10000
        gate_mass = 3 * low / (1 + 3 * low)
        lower_threshold = lower_tail_threshold(gate_mass)
        mass_intervals.append((high, gate_mass, lower_threshold ** 2))

    # Normal quantile Phi^{-1}(2/3) is below 431/1000.
    upper_threshold = arb(431) / 1000
    assert (ONE + (upper_threshold / ROOT2).erf()) / 2 > arb(2) / 3

    minimum_gap = ONE
    for rate_index in range(880, 975):
        low = arb(rate_index) / 1000
        high = arb(rate_index + 1) / 1000
        angle = low.acos()
        inverse_scales = [ONE / (ONE + (angle * j / N).cos()) for j in range(N)]
        score_floor = high.acos() / (2 * PI) * (
            -(upper_threshold ** 2) / (ONE + high)
        ).exp()
        leakage = 3 * (-arb(9) / 2).exp()
        for mass_upper, gate_mass, threshold_sq in mass_intervals:
            upper_gate_loss = angle / (2 * PI * N * gate_mass) * sum(
                (-threshold_sq * inverse_scale).exp()
                for inverse_scale in inverse_scales
            )
            own_cut_floor = ONE - mass_upper * (ONE / 2).exp() / (ONE - high ** 2)
            expense = 3 * (upper_gate_loss * (2 * mass_upper + arb(2) / 3 - score_floor) - score_floor)
            gap = own_cut_floor - expense - leakage
            assert gap > arb(1) / 100, (rate_index, mass_upper, gap)
            if gap < minimum_gap:
                minimum_gap = gap
    print("checked slabs", 95 * len(mass_intervals))
    print("smallest observed gap ball after leakage", minimum_gap)
    print("uniform certified margin after leakage > 1/100")

def certify_high_rate_constants():
    r0 = arb(39) / 40
    support_factor = (ONE / 8).exp()
    assert support_factor < arb(567) / 500
    assert (2 * support_factor * arb(21) / 20).sqrt() < arb(1543) / 1000
    density_factor = arb(20) / 21 * (-(ONE / 8) - arb(21) / (8 * 79)).exp()
    assert density_factor > arb(812) / 1000

    z0 = arb(63) / 50
    disk_scale = arb(1543) / (1000 * z0)
    tail = (ONE - (disk_scale / ROOT2).erf()) / 2
    phi0 = ONE / (2 * PI).sqrt()
    phi_scale = phi0 * (-(disk_scale ** 2) / 2).exp()
    disk_cut = tail + (2 * phi0 - phi_scale) / disk_scale - (ONE / 2 - tail) / (disk_scale ** 2)
    assert arb(812) / 1000 * disk_cut / z0 > arb(224) / 1000
    mehler_coefficient = arb(567) / 500
    for z in (z0, arb(4)):
        assert (ONE - mehler_coefficient / z ** 2) / z > arb(224) / 1000
    assert ONE - mehler_coefficient / 16 > arb(929) / 1000

    for inverse_mass, upper in ((100, arb(94) / 1000), (50, arb(117) / 1000)):
        mass = ONE / inverse_mass
        gate_mass = 3 * mass / (ONE + 3 * mass)
        a = lower_tail_threshold(gate_mass)
        assert a > ONE
        assert mass.sqrt() * (-(a ** 2) / 2).exp() / (2 * PI * r0 * gate_mass) < upper

    upper_balance_threshold = arb(431) / 1000
    assert (-(upper_balance_threshold ** 2) / (ONE + r0)).exp() / (2 * PI) > arb(144) / 1000
    upper_gate_threshold = arb(86) / 25
    gate_mass_low = arb(3) / 10003
    assert (ONE - (upper_gate_threshold / ROOT2).erf()) / 2 < gate_mass_low
    assert phi0 / r0 * (upper_gate_threshold + ONE / upper_gate_threshold) * (ONE - r0 ** 2).sqrt() < arb(342) / 1000

    assert 8 * (-arb(119) / 20).exp() < arb(21) / 1000
    assert 3 * (arb(1) / 50 + arb(2) / 3) * arb(94) / 1000 < arb(205) / 1000
    assert 3 * (arb(1) / 25 + arb(2) / 3) * arb(117) / 1000 - arb(432) / 10000 < arb(205) / 1000
    assert 3 * (arb(1) / 25 + arb(2) / 3) * arb(342) / 1000 < arb(726) / 1000
    assert arb(922) / 1000 * arb(224) / 1000 > arb(205) / 1000
    assert arb(922) / 1000 * arb(929) / 1000 > arb(726) / 1000
    print("checked analytic high-rate comparison constants")


if __name__ == "__main__":
    check_pair_expansion()
    certify()
    certify_high_rate_constants()
