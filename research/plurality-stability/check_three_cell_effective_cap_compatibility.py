"""Replay the three explicit high-rate comparisons for actual radial widths."""

from fractions import Fraction
from math import ceil

from flint import arb, ctx


def enclose(value):
    return arb(value.numerator) / value.denominator


def verify():
    ctx.prec = 192
    q = Fraction
    c0 = q(1, 20)
    b, theta = q(1, 50), q(2, 5)
    assert theta <= (1 - b) / 2
    K = max(2 / (1 - b), (1 - b) / (q(1, 2) - b))
    width_factor = 3 * (1 - theta) / (4 * theta * (1 - b)) + (2 + K) * theta
    rows = (
        (q(".97"), q(1, 200), q("1.5e-9"), q(".01")),
        (q(".99"), q(1, 1000), q("1e-10"), q(".01")),
        (q(".999"), q(1, 10000), q("4e-12"), q(".0008")),
    )
    for upper, cap_buffer, eps, margin in rows:
        last_cap = q(1, 3) - cap_buffer
        width_floor = q(1, 3) - cap_buffer / 2
        assert q(1, 4) <= last_cap < width_floor < q(1, 3) - eps
        assert width_floor >= 2 * c0 * width_factor
        gamma = min(c0, width_floor - last_cap)
        N = ceil((1 - 2 * width_floor) / (2 * c0))
        eta = enclose(gamma) ** 2 / enclose(gamma).sqrt() / (800 * (12 * N + 1))
        assert enclose(2 * eps) <= eta
        low_cap = 4 * eps / (3 * b)
        assert 0 < low_cap < c0
        pi = arb.pi()
        zeta = enclose(2 * last_cap).cos_pi() + arb(1) / 2
        assert zeta > 0
        r = enclose(upper)
        reserve = (
            4 * (1 - r) * (3 * (1 + r) / 4 - 1)
            - r * zeta
            - 2 * r * (2 * pi * enclose(eps) + 2 * pi**2 * enclose(low_cap)**2)
            * (1 + 20000 * r**2 / (1 - r**2))
        )
        assert reserve > enclose(margin), (upper, reserve, margin)
        print(f"[.95, {upper}] eta > {float(eta.lower()):.10g}, "
              f"relative coefficient reserve > {float(reserve.lower()):.10g}")

    # Uniform exterior terms for the largest band.
    pi = arb.pi()
    T = 10**6
    k = arb(1) / 2000
    d_inv = arb(501)
    assert 1 - enclose(q(".999"))**2 > 1 / d_inv
    assert (1 - enclose(q(".999"))) / (1 + enclose(q(".999"))) > k
    assert (-k * T).exp() * d_inv**2 / k * ((pi / k).sqrt() + 1 / k) < enclose(q("1e-200"))
    assert 4 * d_inv**2 * (2 * pi).sqrt() * (1 + T) * (-k * T / 2).exp() < enclose(q("1e-90"))
    assert 24 * (-1000 * ((pi / 24).cos() - (pi / 12).cos())).exp() < enclose(q(1, 25))
    assert enclose(q(".95"))**2 * T > 1000
    assert (-enclose(q(".95"))**2 * T / 4).exp() < arb(1) / 2
    assert pi.sqrt() > enclose(q(3, 2))
    print("Exterior remainder bounds passed at t=10**6 throughout [.95,.999].")


if __name__ == "__main__":
    verify()
