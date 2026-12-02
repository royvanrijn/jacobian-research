#!/usr/bin/env python3
"""Verify early correction menus in the 574-term window at depth thirteen."""

import argparse
import lzma
from math import comb
from pathlib import Path

P = 41
WIDTH = 14 * P
SITES = 6 * P
ANCHORS = {0, 2, 3, 4, 5, 10}
COVER_ROWS = {0, 1, 4, 7, 8, 9, 15, 16, 17, 23, 24, 25, 32, 33, 40}
ADAPTIVE_ROWS = {0, 1, 4, 5, 8, 9, 13, 17, 21, 25, 29, 33, 37}
PROJECTED = P**2
BOUNDARY_STEP = P**13
CUTOFF = P**19
MODULUS = CUTOFF * PROJECTED


def weights(boundary):
    result = [1]
    for j in range(1, SITES + 1):
        result.append(result[-1] * (boundary - WIDTH + j) % MODULUS)
    return result


def value(mask, values):
    total = 0
    while mask:
        bit = mask & -mask
        total += values[bit.bit_length() - 1]
        mask -= bit
    return total % MODULUS


def pair(positive, negative):
    if min(positive, negative) < 0 or (positive | negative) >= 1 << SITES:
        raise ValueError("signed correction exceeds the early window")
    if positive & negative:
        raise ValueError("overlapping signs in one correction")
    return positive, negative


def fixed_pair(path, offset=0):
    rows = path.read_text().splitlines()
    if len(rows) != 2 or any(len(row) != (SITES - offset + 3) // 4 for row in rows):
        raise ValueError(f"invalid packed pair in {path}")
    return pair(*(int(row, 16) << offset for row in rows))


def affine_difference(mask_pair, base, step, inverse):
    positive, negative = mask_pair
    a = (value(positive, base) - value(negative, base)) % MODULUS
    at_one = (value(positive, step) - value(negative, step)) % MODULUS
    if a % CUTOFF or at_one % CUTOFF:
        raise ValueError("correction does not preserve the coarse residue")
    return a // CUTOFF * inverse % PROJECTED, (at_one - a) // CUTOFF * inverse % PROJECTED


def verify_anchors(base):
    reserved = 0
    for start in range(0, SITES, P):
        support = {0}
        scale = P**(start // P)
        for offset in ANCHORS:
            j = start + offset
            if base[j] % scale:
                raise ValueError("unexpected ordinary-anchor valuation")
            digit = base[j] // scale % P
            support |= {(x + digit) % P for x in support}
            reserved |= 1 << j
        if len(support) != P:
            raise ValueError("incomplete anchor layer")
    return reserved


def verify_triple(base, step, inverse, reserved, sources):
    old_pos, old_neg = fixed_pair(sources / "erdos404_prime41_size12_early_switch.txt", P)
    new_pos, new_neg = fixed_pair(sources / "erdos404_prime41_size13_compatible_switch.txt")
    positive, negative = old_pos | new_pos, old_neg | new_neg
    if positive & negative or (positive | negative) & reserved:
        raise ValueError("signed switches disagree or use an anchor")

    # Each move uses one signed switch from a single common reference mask.
    # Signs can agree on overlapping sites because the moves are alternatives.
    reference = negative
    choices = ((reference & ~old_neg) | old_pos, (reference & ~new_neg) | new_pos)
    shifts = [affine_difference((choice & ~reference, reference & ~choice), base, step, inverse)
              for choice in choices]
    if shifts != [(120, 0), (1298, 369)]:
        raise ValueError(f"unexpected affine shifts {shifts}")
    for u in range(PROJECTED):
        if len({0, *((a + u*b) % PROJECTED for a, b in shifts)}) != 3:
            raise ValueError(f"projected masks collide at parameter {u}")
    print(f"Verified three compatible masks for every parameter, using {(positive | negative).bit_count()} early sites.")
    print(f"Projected shifts in 328-term units: 0, {shifts[0][0]}, {shifts[1][0]} + {shifts[1][1]}u.")
    return [(0, 0), *shifts], (positive, negative)


def minimum_cyclic_cover(period, offsets):
    """Minimum membership bits on a cycle covered by those offsets."""
    history = (1 << max(offsets)) - 1
    earlier = sum(1 << (offset - 1) for offset in offsets if offset)
    best = period + 1
    for start in range(history + 1):
        costs = {start: 0}
        for _ in range(period):
            next_costs = {}
            for state, cost in costs.items():
                for selected in (0, 1):
                    if not (selected or state & earlier):
                        continue
                    next_state = ((state << 1) | selected) & history
                    next_costs[next_state] = min(
                        next_costs.get(next_state, period + 1), cost + selected
                    )
            costs = next_costs
        # The preceding bits of the first row come from the end of the cycle.
        best = min(best, costs.get(start, period + 1))
    return best


def verify_projection_cover(shifts):
    low_offsets = {a % P for a, _ in shifts}
    if any(b % P for _, b in shifts):
        raise ValueError("the low projection depends on the boundary")
    if len({(x+d) % P for x in COVER_ROWS for d in low_offsets}) != P:
        raise ValueError("the proposed quotient cover has holes")

    # This affine change of coordinates makes the cyclic memory width five.
    offsets = {15 * (d - 27) % P for d in low_offsets}
    if offsets != {0, 1, 5}:
        raise ValueError(f"unexpected normalized offsets {offsets}")
    minimum = minimum_cyclic_cover(P, offsets)
    if len(COVER_ROWS) != minimum:
        raise ValueError(f"unexpected minimum quotient cover size {minimum}")
    print(f"Verified the conditional projection cover on {P*minimum} complete fibres.")
    print(f"Its {minimum} quotient rows are minimal for the three shifts.")


def verify_adaptive(path, existing, shifts, base, step, inverse, reserved):
    # For each boundary a single fourth move must cover all the low
    # digits missed by the regular moves from the thirteen selected rows.
    regular = {a % P for a, _ in shifts}
    covered = {(row + d) % P for row in ADAPTIVE_ROWS for d in regular}
    holes = set(range(P)) - covered
    if holes != {12, 16, 20, 24}:
        raise ValueError(f"unexpected uncovered low digits {holes}")
    targets = {d for d in range(P) if all((x-d) % P in ADAPTIVE_ROWS for x in holes)}

    # The previously checked late projected classes are exactly 0 and 1
    # here. Distinct low digits ensure distinct complete projected fibres.
    eight = {
        d for d in range(P)
        if len({(x+t) % P for x in (0, 1) for t in (regular | {d})}) == 8
    }

    coarse = CUTOFF // P
    next_digit = CUTOFF * P
    contributions = set()
    previous = ""
    with path.open(encoding="ascii") as source:
        for line in source:
            row = line.rstrip("\n")
            if row <= previous:
                raise ValueError("adaptive witnesses must be distinct and sorted")
            previous = row
            positive, negative = pair(*map(lambda x: int(x, 16), row.split()))
            if positive & existing[1] or negative & existing[0]:
                raise ValueError("adaptive witness is incompatible with a regular move")
            if (positive | negative) & reserved:
                raise ValueError("adaptive witness uses an anchor")
            a = (value(positive, base) - value(negative, base)) % next_digit
            at_one = (value(positive, step) - value(negative, step)) % next_digit
            if a % coarse or at_one % coarse:
                raise ValueError("adaptive witness fails the relaxed guard")
            contributions.add((a // coarse, (at_one - a) // coarse % PROJECTED))

    for u in range(PROJECTED):
        active = set()
        for a, b in contributions:
            scaled = (a + u*b) % PROJECTED
            if scaled % P == 0:
                active.add(scaled // P * inverse % P)
        if active.isdisjoint(targets):
            raise ValueError(f"no adaptive fourth move covers parameter {u}")
        if active.isdisjoint(eight):
            raise ValueError(f"no adaptive fourth move gives eight fibres at parameter {u}")
    print(f"Verified the conditional projection cover on {P*len(ADAPTIVE_ROWS)} complete fibres.")
    print(f"An adaptive fourth move works at each of {PROJECTED} parameters,"
          f" using {len(contributions)} checked affine increments.")
    print("Verified a possible fourth move giving eight distinct fibres from classes 0 and 1 at each parameter.")


def verify_alternatives(path, base, step, inverse, reserved):
    shifts = set()
    with lzma.open(path, "rt", encoding="ascii") as source:
        previous = ""
        for line in source:
            row = line.rstrip("\n")
            if row <= previous:
                raise ValueError("alternative witness lines must be distinct and sorted")
            previous = row
            positive, negative = pair(*map(lambda s: int(s, 16), row.split()))
            if (positive | negative) & reserved:
                raise ValueError("alternative uses an anchor")
            shifts.add(affine_difference((positive, negative), base, step, inverse))
    minimum = PROJECTED
    for u in range(PROJECTED):
        options = {(a + u*b) % PROJECTED for a, b in shifts}
        minimum = min(minimum, len({min(x, PROJECTED - x) for x in options if x}))
    holes = max(k for k in range(PROJECTED) if comb(k, 2) < minimum)
    constant = sorted({min(a, PROJECTED - a) for a, b in shifts if a and not b})
    print(f"{len(shifts)} affine switches with at least {minimum} distinct nonzero shifts up to sign at every parameter.")
    print(f"Constant projected shifts up to sign: {constant}.")
    print(f"At any parameter these alternatives repair every projected hole set of size at most {holes}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adaptive", type=Path, help="sorted compatible signed pairs")
    parser.add_argument("--alternatives", type=Path, help="sorted compressed signed pairs")
    args = parser.parse_args()
    base, step = weights(0), weights(BOUNDARY_STEP)
    multiplier = P**6
    if base[SITES] % multiplier or (base[SITES] // multiplier) % P == 0:
        raise ValueError("unexpected normalization multiplier")
    if (step[SITES] - base[SITES]) % (multiplier * PROJECTED):
        raise ValueError("normalization multiplier changes the projected unit")
    inverse = pow(base[SITES] // multiplier, -1, PROJECTED)
    reserved = verify_anchors(base)
    shifts, existing = verify_triple(base, step, inverse, reserved, Path(__file__).parent)
    verify_projection_cover(shifts)
    if args.adaptive:
        verify_adaptive(args.adaptive, existing, shifts, base, step, inverse, reserved)
    if args.alternatives:
        verify_alternatives(args.alternatives, base, step, inverse, reserved)


if __name__ == "__main__":
    main()
