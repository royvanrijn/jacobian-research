#!/usr/bin/env python3
"""Verify top-digit switches in the 287- and 328-term depth-twelve windows.

At each N = 41^12 u, two of the available masks differ by a sum of
valuation exactly 17 in units of (N-287)!, or v_41((N-1)!)+11 in
factorial units. The pair and its common residue modulo 41^17 may
depend on u for the adaptive witness. In either window a fixed pair
also works at every u.
"""

from pathlib import Path

P = 41
WIDTH = 7 * P
SCALE = P**12
CUTOFF = P**17
MODULUS = P**18
ANCHORS = {0, 2, 3, 4, 5, 10}

# Least significant bit first within each byte. Bit k selects the kth
# primary site in increasing order of factorial index.
MASK_BYTES = (
    "1ded0087da464fa89c55223f3ab31e1126461200",
    "b03a7ffbbd87ed3d9a16692f6d6eb8cac2890801",
    "08cef7fc5dfc44ef8a7c5ec3a280db1c32ea9401",
    "1d9057fbe34c6afe5baedd55e21683bc7a66a701",
    "0a2b5375cf955094f3dd4e25682ec05684883b01",
)
FIXED_MASK_BYTES = (
    "42de4178e71a1b761871a79452e38c7721188ea256634f00",
    "4cc11ea987a0c646dd0f2e6149ba11935eb1a1ec1a98c605",
)
FIXED_NARROW_MASK_BYTES = (
    "cb531d7739272aa5a4a170b5207aa8bedd960700",
    "81c8b7f9fc85dffa57038bc4876c45fc2b921b00",
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def primary_sites(width):
    rows = Path(__file__).with_name("erdos404_reusable_palettes.txt").read_text().splitlines()
    palette_rows = rows[P:P + P**2]
    palette = 0
    for row in palette_rows:
        palette |= int(row, 16)
    require(len(palette_rows) == P**2 and palette.bit_count() == 57, "wrong palette footprint")
    require(palette >> (2 * P) == 0, "palette enters the final anchor layer")
    sites = [
        j for j in range(width - P)
        if j % P not in ANCHORS
        and (j < width - 3 * P or (palette >> (j - (width - 3 * P))) & 1 == 0)
    ]
    require(len(sites) == 35*(width//P-1)-57, "wrong primary footprint")
    return sites


def values(boundary, masks, width=WIDTH, modulus=MODULUS):
    """Evaluate the selected products directly modulo the full precision."""
    weights = [1]
    for j in range(1, width):
        weights.append(weights[-1] * (boundary - width + j) % modulus)
    return [sum(weights[j] for j in selection) % modulus for selection in masks]


def print_footprint(label, sites):
    # Bit j of this bitmap denotes (N-WIDTH+j)!.
    footprint = sum(1 << j for j in sites)
    print(f"{label} {len(sites)} sites, offset bitmap {footprint:x}")


def decode(width, packed_masks):
    sites = primary_sites(width)
    masks = []
    for text in packed_masks:
        mask = int.from_bytes(bytes.fromhex(text), "little")
        require(mask >> len(sites) == 0, "mask uses a non-primary site")
        masks.append({j for k, j in enumerate(sites) if (mask >> k) & 1})
    return masks


def verify_adaptive():
    masks = decode(WIDTH, MASK_BYTES)

    # Terms of degree at least two vanish modulo 41^18 at every 41^12 u.
    # Direct evaluations at 0 and 41^12 recover the two needed coefficients.
    constants = values(0, masks)
    step_values = values(SCALE, masks)
    derivative_terms = [(b - a) % MODULUS for a, b in zip(constants, step_values)]
    require(all(a % P**14 == 0 for a in constants), "wrong constant guard")
    require(all(b % P**16 == 0 for b in derivative_terms), "wrong derivative guard")
    require((constants[0] - constants[1]) % MODULUS == 2 * CUTOFF, "wrong binary intercept")
    require((derivative_terms[0] - derivative_terms[1]) % MODULUS == (P - 11) * CUTOFF,
            "wrong binary slope")

    # The binary difference is 41^17(2-11u) modulo 41^18, with the
    # sole exceptional parameter class u=30 modulo 41.
    exceptional = values(SCALE * 30, masks[2:])
    advanced = values(SCALE * (30 + P), masks[2:])
    require(all(a % CUTOFF == P**14 * 1745 for a in exceptional), "wrong exceptional row")
    require([a // CUTOFF for a in exceptional] == [5, 12, 40], "wrong exceptional intercepts")
    require([((b - a) % MODULUS) // CUTOFF for a, b in zip(exceptional, advanced)] == [9, 15, 11],
            "wrong exceptional slopes")

    # Removing a common intersection from a group translates all its
    # sums by the same amount, so the switch needs only its varying sites.
    binary_common = set.intersection(*masks[:2])
    triple_common = set.intersection(*masks[2:])
    binary = [mask - binary_common for mask in masks[:2]]
    triple = [mask - triple_common for mask in masks[2:]]
    binary_sites, triple_sites = set.union(*binary), set.union(*triple)
    used = binary_sites | triple_sites
    require((len(set.union(*masks)), len(binary_sites), len(triple_sites), len(used))
            == (149, 83, 105, 137), "wrong switch footprint")

    # Original sums depend only on u modulo 41^2 by the derivative guard.
    # The differences in the reduced groups are unchanged at every u.
    for u in range(P**2):
        pool = values(SCALE * u, triple if u % P == 30 else binary)
        require(len({x % CUTOFF for x in pool}) == 1, f"lower residues disagree at u={u}")
        require(len(set(pool)) >= 2, f"no difference of valuation 17 at u={u}")

    print(f"Verified valuation 17 in window units at all {P**2} boundary classes.")
    print_footprint("Original five masks", set.union(*masks))
    print_footprint("Reduced binary group", binary_sites)
    print_footprint("Reduced exceptional group", triple_sites)
    print_footprint("Reduced union", used)


def verify_fixed():
    width = 8*P
    modulus = P**19
    first, second = decode(width, FIXED_MASK_BYTES)
    first, second = first-second, second-first
    require(len(first) == len(second) == 52, "wrong 328-term switch footprint")
    for boundary in (0, SCALE):
        left, right = values(boundary, (first, second), width, modulus)
        require((left-right) % modulus == 23*P**18, "wrong 328-term constant switch")
    # The affine dependence on u modulo 41^19 makes the two checks sufficient.
    print("Verified fixed 328-term switch, valuation 18 and digit increment 23.")
    print_footprint("Fixed switch", first | second)


def verify_fixed_narrow():
    first, second = decode(WIDTH, FIXED_NARROW_MASK_BYTES)
    require(len(first | second) == 119, "wrong original 287-term switch footprint")
    first, second = first-second, second-first
    require((len(first), len(second)) == (38, 43), "wrong reduced 287-term switch footprint")

    # One extra digit gives the exact derivative valuation as well.
    # The quadratic and higher terms vanish at both moduli.
    modulus = P * MODULUS
    left, right = values(0, (first, second), modulus=modulus)
    constant = (right-left) % modulus
    left, right = values(SCALE, (first, second), modulus=modulus)
    derivative_term = (right-left-constant) % modulus
    require(constant % MODULUS == 24 * CUTOFF, "wrong 287-term switch constant")
    require(derivative_term == 28 * MODULUS, "wrong 287-term switch derivative")
    # The derivative term vanishes modulo 41^18 at every 41^12 u.
    print("Verified fixed 287-term switch, valuation 17 and digit increment 24.")
    print_footprint("Fixed 287-term switch", first | second)


if __name__ == "__main__":
    verify_adaptive()
    verify_fixed_narrow()
    verify_fixed()
