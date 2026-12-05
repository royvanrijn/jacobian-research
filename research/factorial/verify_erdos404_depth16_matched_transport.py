#!/usr/bin/env python3
"""Replay the literal depth-sixteen matched residual transport at 257."""

from pathlib import Path


P = 257
WIDTH = 6 * P
MODULUS = P**21
COARSE = P**20
GUARD = P**13
ANCHORS = sum(1 << j for j in (4, 9, 43, 115, 143, 165, 199, 211, 234))
MIDDLE = sum(1 << j for j in [j for j in range(P) if not (ANCHORS >> j) & 1][:240])
TARGETS = (0, 10_000_000_000)
DEFORMED_SUPPORT_RANGES = ((222, 246), (223, 244))


def evaluate(weights, derivatives, mask, layer, allowed):
    assert mask >= 0 and mask & ~allowed == 0
    sites = [layer * P + j for j in range(P) if (mask >> j) & 1]
    total = sum(weights[j] for j in sites)
    assert total % GUARD == 0
    return total, sum(derivatives[j] for j in sites) % P


def replay_cases(records, boundary, carry_masks):
    start = boundary - WIDTH
    weights = [1]
    derivatives = [0]
    for j in range(1, WIDTH):
        factor = start + j
        derivatives.append((weights[-1] + factor * derivatives[-1]) % P)
        weights.append(weights[-1] * factor % MODULUS)
    unit, rem = divmod(weights[3 * P], P**3)
    assert rem == 0 and unit % P
    allowed = ((1 << P) - 1) ^ ANCHORS

    carry = [evaluate(weights, derivatives, mask, 0, allowed) for mask in carry_masks]
    inverse_unit = pow(unit, -1, P)

    for target, support_range in zip(TARGETS, DEFORMED_SUPPORT_RANGES, strict=True):
        label, target_text = next(records).split()
        assert label == "target" and int(target_text) == target
        wanted = GUARD * unit * target % MODULUS
        outer = []
        for i in range(len(carry)):
            label, row, early_text, late_text = next(records).split()
            assert label == "outer" and int(row) == i
            first, ds = evaluate(weights, derivatives, int(early_text, 16), 1, allowed)
            second, dt = evaluate(weights, derivatives, int(late_text, 16), 2, allowed)
            assert (carry[i][0] + first + second - wanted) % P**17 == 0
            outer.append((first + second, ds + dt))

        label, edge_count = next(records).split()
        assert label == "edges" and int(edge_count) == len(carry) + P - 1
        row_mass = [0] * len(carry)
        digit_mass = [0] * P
        pairs = set()
        affine_digits = set()
        for _ in range(int(edge_count)):
            row, digit, mass, early_text, middle_text = next(records).split()
            i, z, count = int(row), int(digit), int(mass)
            assert 0 <= i < len(carry) and 0 <= z < P and count > 0
            assert (i, z) not in pairs
            pairs.add((i, z))
            early, de = evaluate(weights, derivatives, int(early_text, 16), 3, allowed)
            middle, dm = evaluate(weights, derivatives, int(middle_text, 16), 4, MIDDLE)
            combined = carry[i][0] + outer[i][0] + early + middle
            slope = inverse_unit * (carry[i][1] + outer[i][1] + de + dm) % P
            affine_digits.add((z, slope))
            # The five masks occupy separate factorial layers.
            # The equality verifies the coarse match and the fine digit.
            assert (combined - wanted - COARSE * unit * z) % MODULUS == 0
            row_mass[i] += count
            digit_mass[z] += count

        assert row_mass == [P] * len(carry)
        assert digit_mass == [len(carry)] * P
        assert (P - 1) * sum(c * c for c in digit_mass) < sum(digit_mass)**2
        print(f"N={boundary}, target {target}: {len(pairs)} legal weighted edges and collision 1/{P}")
        if boundary == P**16:
            sizes = [
                len({(z + h * slope) % P for z, slope in affine_digits})
                for h in range(1, P)
            ]
            assert (min(sizes), max(sizes)) == support_range
            print(f"  {P - 1} nonzero shifts by p^20: support {min(sizes)}–{max(sizes)}")


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization to keep the arithmetic checks")

    here = Path(__file__).parent
    carry_file = here / "erdos404_prime257_depth16_auxiliary_masks.txt"
    certificate_file = here / "erdos404_prime257_depth16_matched_transport.txt"
    carry_masks = [int(line.split()[-1], 16) for line in carry_file.read_text().splitlines()]
    assert len(carry_masks) == len(set(carry_masks)) == 369

    records = iter(certificate_file.read_text().splitlines())
    replay_cases(records, P**16, carry_masks)
    assert next(records) == "overdivisible 0"
    replay_cases(records, P**21, carry_masks)
    assert next(records, None) is None


if __name__ == "__main__":
    main()
