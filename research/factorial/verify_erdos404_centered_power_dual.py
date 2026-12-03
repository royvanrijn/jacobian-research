"""Verify the finite rank-three dual for promoted factorial power rows."""

from fractions import Fraction
from math import comb, factorial

P = 257
RADIUS = 128
OFFSET_CUTOFF = 260
POWER_CUTOFF = 8
ANCHOR_OFFSETS = (4, 9, 43, 115, 143, 165, 199, 211, 234)


def centered_residue(offset):
    return (offset + RADIUS) % P - RADIUS


def dual_entries():
    entries = {
        -RADIUS: -Fraction(1, RADIUS),
        -1: Fraction(1),
        0: Fraction(23, 50),
    }
    for j in range(-RADIUS + 1, -1):
        sign = -1 if j % 2 == 0 else 1
        entries[j] = sign * (1 - abs(entries[j - 1])) / (-j)
    for j in range(1, RADIUS):
        entries[j] = (1 - entries[j - 1]) / j
    entries[RADIUS] = (1 + entries[RADIUS - 1]) / (RADIUS + 1)
    return entries


def coefficient(power, offset, j):
    numerator = sum(
        (-1)**i * comb(j, i) * (offset - i)**power for i in range(j + 1)
    )
    result, remainder = divmod(numerator, factorial(j))
    assert remainder == 0
    return result


def quadratic_value(entries, power, offset):
    components = [Fraction(0) for _ in range(3)]
    for j in range(power + 1):
        residue = centered_residue(offset - j)
        zone = 0 if residue < -1 else 1 if residue == -1 else 2
        components[zone] += coefficient(power, offset, j) * entries[residue]
    return sum(value**2 for value in components)


def main():
    entries = dual_entries()
    assert min(abs(value) for value in entries.values()) > Fraction(1, 130)
    assert max(abs(value) for value in entries.values()) == 1
    trace = sum(value**2 for value in entries.values())
    assert trace < Fraction(2252, 1000)
    omitted_trace = sum(entries[centered_residue(-1-j)]**2 for j in ANCHOR_OFFSETS)
    assert trace - omitted_trace < Fraction(2211, 1000)
    for power in range(1, POWER_CUTOFF + 1):
        for offset in range(-OFFSET_CUTOFF, OFFSET_CUTOFF + 1):
            assert quadratic_value(entries, power, offset) >= 1, (power, offset)

    high_power_tail = (
        Fraction(8, 3 * 2**18) * (1 + Fraction(2, 17))
        + Fraction(4, 3 * 511**2)
        + Fraction(4, 3 * 255**2)
        + Fraction(12, 254**2)
    )
    remote_offset_tail = Fraction(4, 3 * OFFSET_CUTOFF**3)
    assert high_power_tail + remote_offset_tail < Fraction(3, 10_000)

    exponent = Fraction(22, 7)**2 * Fraction(22523, 10_000) / (4 * P)
    log_two_lower = 2 * sum(
        Fraction(1, (2 * j + 1) * 3**(2 * j + 1)) for j in range(4)
    )
    assert exponent < 8 * log_two_lower / (P - 1)
    quadratic_energy = Fraction(22113, 10_000) / (4 * P)
    pi_squared_upper = Fraction(22, 7)**2
    jensen_exponent = pi_squared_upper * quadratic_energy / (
        1 - pi_squared_upper * quadratic_energy / (2 * Fraction(9, 10))
    )
    assert jensen_exponent < 8 * log_two_lower / (P - 1)
    print(f"{POWER_CUTOFF * (2 * OFFSET_CUTOFF + 1)} exact dual-row inequalities")
    print("Trace per period below 2.252")
    print("Tail reciprocal norm sum below 0.0003 per center")
    print("Quadratic product exponent below log(257)/256")
    print("Fixed-anchor Jensen exponent below log(257)/256")


if __name__ == "__main__":
    main()
