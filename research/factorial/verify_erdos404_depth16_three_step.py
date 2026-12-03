#!/usr/bin/env python3
"""Replay the three-step reserved walk at depth 16 for p=257."""

P = 257
WIDTH = 6 * P
COARSE = P**20
FULL = P**21
LINEAR_MODULUS = P**5
ANCHORS = {4, 9, 43, 115, 143, 165, 199, 211, 234}

OFFSETS = {
    -3: (36, 46, 50, 53, 87, 98, 120, 138, 182, 208, 250),
    -2: (10, 15, 82, 88, 105, 106, 161, 197),
    -1: (7, 25, 31, 41, 42, 51, 84, 93, 114, 133, 167, 194, 205, 216, 217,
         228, 245, 246, 252, 254),
    1: (32, 44, 56, 65, 70, 80, 81, 90, 94, 101, 104, 109, 110, 121, 126,
        136, 149, 156, 173, 178, 180, 203, 206, 226, 229, 230, 232, 240, 242),
    2: (0, 6, 64, 78, 127, 164, 179, 212, 221, 224, 231, 241, 244),
    3: (47, 153, 170, 193, 236),
}


def factorial_values(boundary):
    values = [1]
    for j in range(1, P):
        values.append(values[-1] * (boundary - WIDTH + j) % FULL)
    return values


def main():
    terms = [(j, c) for c, offsets in OFFSETS.items() for j in offsets]
    sites = {j for j, _ in terms}
    assert len(terms) == len(sites) == 86
    assert all(0 <= j < P for j in sites)
    assert sites.isdisjoint(ANCHORS)
    assert max(abs(c) for _, c in terms) == 3

    constants = factorial_values(0)
    anchor_residues = {0}
    for offset in ANCHORS:
        anchor_residues |= {(value + constants[offset]) % P for value in anchor_residues}
    assert len(anchor_residues) == P

    derivatives = [0]
    for j in range(1, P):
        derivatives.append((constants[j - 1] + (j - WIDTH) * derivatives[-1])
                           % LINEAR_MODULUS)
    constant = sum(c * constants[j] for j, c in terms) % FULL
    linear = sum(c * derivatives[j] for j, c in terms) % LINEAR_MODULUS
    assert constant == 215 * COARSE
    assert linear == 0
    assert (P**16) ** 2 % FULL == 0
    assert P**16 * LINEAR_MODULUS == FULL

    steps = [
        ([j for j, c in terms if c >= step], [j for j, c in terms if c <= -step])
        for step in (1, 2, 3)
    ]
    assert set().union(*(set(plus + minus) for plus, minus in steps)) == sites
    for parameter in (0, 1, 2, P, P**5):
        values = factorial_values(P**16 * parameter)
        increments = [
            sum(values[j] for j in plus) - sum(values[j] for j in minus)
            for plus, minus in steps
        ]
        assert sum(increments) % FULL == constant

    print(f"sites={len(sites)} steps={len(steps)} fine_digit={constant // COARSE}")


if __name__ == "__main__":
    main()
