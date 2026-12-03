"""Verify the explicit constants in the width-lattice parity implication."""

from flint import arb, ctx


def verify(right, denominator, low_power, high, chord_exp, angular_exp):
    eta = arb(1) / denominator
    left = arb(7601) / 10000
    low_t = arb(1) / 2**low_power
    high_t = arb(high)
    pi = arb.pi()
    c_lattice = 3 * (4 - pi) / 8

    tail = 2 * (1 - (-low_t).exp() + (-high_t).exp())
    first_mode = 2 * left * low_t * (-2 * right * high_t / (1 - right)).exp()
    tilt = low_t.sqrt() * (-right**2 * high_t / (1 - right**2)).exp()
    chord = 4 * (3 * arb(10)**(-chord_exp) / (c_lattice * tilt)).sqrt()
    angular = 2 * pi * (3 * arb(10)**(-angular_exp) / first_mode).sqrt()

    assert tail < eta / 8, tail
    assert chord < eta / 4, chord
    assert angular < eta / 4, angular
    return tail / eta, chord / eta, angular / eta


def chord_reserve():
    chi = arb(34) / 15
    radius = arb(11)
    width = arb(1) / 20000 - (-radius).exp()
    assert width > 0
    inverse_tilt = 2 * chi.exp() + (chi * radius).exp() / chi
    lower = (4 - arb.pi()) * width**2 / (2 * inverse_tilt)
    assert lower > arb(10)**-20, lower
    return lower


if __name__ == "__main__":
    ctx.prec = 160
    for args in ((arb(83) / 100, 128000, 22, 16, 33, 89),
                 (arb(7) / 8, 30000, 21, 14, 36, 107)):
        print("Normalized bounds for discarded radii, sine chord and angular loss")
        print(*verify(*args), sep="\n")
    print("Chord reserve from the width-only contact bound", chord_reserve())
