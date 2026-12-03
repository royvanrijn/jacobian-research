#!/usr/bin/env python3
"""Replay mixed Taylor label coverage for eight disjoint factorial templates."""

PRIME = 257
CONSTANT_MODULUS = PRIME**2
TAYLOR_LABELS = PRIME * CONSTANT_MODULUS
ORDINARY_ANCHORS = {4, 9, 43, 115, 143, 165, 199, 211, 234}


def weights_at_zero():
    constants = [1]
    derivatives = [0]
    for offset in range(1, PRIME):
        constant = constants[-1]
        constants.append(offset * constant % CONSTANT_MODULUS)
        derivatives.append((constant + offset * derivatives[-1]) % PRIME)
    return list(zip(constants, derivatives))


def count_labels(weights):
    """Update cyclic constant bitsets in each derivative class."""
    constant_mask = (1 << CONSTANT_MODULUS) - 1
    rows = [1] + [0] * (PRIME - 1)
    for constant, derivative in weights:
        shifted = [
            ((row << constant) | (row >> (CONSTANT_MODULUS - constant))) & constant_mask
            for row in rows
        ]
        rows = [rows[index] | shifted[(index - derivative) % PRIME] for index in range(PRIME)]
    return sum(row.bit_count() for row in rows)


def main():
    remaining = [offset for offset in range(PRIME) if offset not in ORDINARY_ANCHORS]
    templates = [remaining[index::8][:29] for index in range(8)]
    assert {len(template) for template in templates} == {29}
    assert len({offset for template in templates for offset in template}) == 8 * 29

    weights = weights_at_zero()
    for template in templates:
        count = count_labels(weights[offset] for offset in template)
        assert count == TAYLOR_LABELS, (template, count)
    print(f"Eight disjoint 29-site templates cover all {TAYLOR_LABELS:,} Taylor labels each.")


if __name__ == "__main__":
    main()
