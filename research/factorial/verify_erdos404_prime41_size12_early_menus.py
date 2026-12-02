#!/usr/bin/env python3
"""Verify disjoint-from-late projected correction pairs in the 533-term window."""

from pathlib import Path

P = 41
WIDTH = 13 * P
SPAN = 5 * P
ANCHORS = {0, 2, 3, 4, 5, 10}
BOUNDARY_STEP = P**12
CUTOFF = P**18
PROJECTED = P**2
MODULUS = CUTOFF * PROJECTED

# Bits of each packed mask refer to the early non-anchor sites in increasing order.
# Each record gives the ordered masks, the projected intercept and slope of
# the second minus the first, and the number of sites after cancellation.
MENUS = (
    ("f52acce8aedc0f7acfbb9f620bba6a64a98c36ad722e",
     "b2efa58992171befaf4fcc75c9b38e0508dce931cf7e", 531, 371, 81),
    ("8f3b2aa1f4c6dc5e53649b1648f5f47234c39f7b606b",
     "5c2da19c429de1fc51102f375a85d758cf3181b9c66c", 29, 1068, 83),
    ("ef23438628b47a17950d62df3cf0342ba481c4390061",
     "533f9601ee0c698815c3d214648cb3cb243e71d99c25", 452, 1503, 85),
    ("77d5a5aa3e47e1596cc4332d740c247b19da9cd1e127",
     "051337a46db5a07ecfeb33d07be84f8d2b514c206c64", 388, 1292, 86),
    ("3a8e55baeb836465ed12ce9fc6dbd76ef090c0006261",
     "4948b37379b5319b2b3b1e6784a21f97bde0cfb2197a", 87, 72, 92),
    ("9137834082297022f83e1a0869b423707f2a0dfea37c",
     "ac2806fd081a430ae5f664fdd1f35e7b8de613a8461d", 229, 1641, 93),
    ("03e8b7dbec50500093245cd41daaf9affd318232e22f",
     "06a0a0a5cc2f99bc8d7b392c93832c10a81dec472d35", 622, 158, 95),
)

def weights(boundary):
    values = [1]
    for j in range(1, SPAN + 1):
        values.append(values[-1] * (boundary - WIDTH + j) % MODULUS)
    return values


def decode(mask, sites):
    number = int.from_bytes(bytes.fromhex(mask), "little")
    if number >> len(sites):
        raise ValueError("mask reaches a non-primary site")
    return {j for i, j in enumerate(sites) if number >> i & 1}


def difference(weights_at_boundary, first, second):
    return (sum(weights_at_boundary[j] for j in second) -
            sum(weights_at_boundary[j] for j in first)) % MODULUS


def check_menu(menu, sites, base, step):
    left, right, intercept, slope, footprint = menu
    first, second = decode(left, sites), decode(right, sites)
    first, second = first - second, second - first
    if len(first | second) != footprint:
        raise ValueError("wrong switch footprint")
    # With N = 41^12 u, degree two and higher vanish modulo 41^20.
    if difference(base, first, second) != CUTOFF * intercept:
        raise ValueError("wrong projected intercept")
    if difference(step, first, second) != CUTOFF * ((intercept + slope) % PROJECTED):
        raise ValueError("wrong projected slope")


def verify_anchor_layers(base, anchors):
    for layer in range(SPAN // P):
        scale = P**layer
        support = {0}
        for j in anchors:
            if j // P != layer:
                continue
            if base[j] % scale:
                raise ValueError("wrong valuation for an anchor")
            digit = base[j] // scale % P
            support |= {(residue + digit) % P for residue in support}
        if len(support) != P:
            raise ValueError(f"incomplete anchor layer {layer}")


def read_signed_switch(lines):
    if len(lines) != 2 or any(len(value) != (SPAN + 3)//4 for value in lines):
        raise ValueError("wrong signed switch mask length")
    masks = [int(value, 16) for value in lines]
    if any(mask < 0 for mask in masks):
        raise ValueError("expected unsigned packed masks")
    if any(mask >> SPAN for mask in masks) or masks[0] & masks[1]:
        raise ValueError("invalid or overlapping signed masks")
    return [{j for j in range(SPAN) if mask >> j & 1} for mask in masks]


def verify_fixed_switch(base, step, factor, sites, path):
    pos, neg = read_signed_switch(path.read_text().splitlines())
    if (len(pos), len(neg)) != (41, 37) or (pos | neg) - set(sites):
        raise ValueError("wrong fixed switch footprint")
    for evaluation in (base, step):
        if difference(evaluation, neg, pos) != CUTOFF * 404:
            raise ValueError("wrong fixed projected shift")
    shift = 404 * pow(factor, -1, PROJECTED) % PROJECTED
    if shift != 120:
        raise ValueError("wrong transported fixed shift")
    print(f"Fixed 78-site switch: 404 in window units, {shift} in late units.")


def verify_archived_switch(base, step, factor, path):
    selection, *signed_masks = path.read_text().splitlines()
    if not selection:
        raise ValueError("empty archived middle selection")
    pos, neg = read_signed_switch(signed_masks)
    if len(pos | neg) != 136:
        raise ValueError("wrong archived footprint")
    verify_anchor_layers(base, set(range(SPAN)) - pos - neg)

    constant = difference(base, neg, pos)
    linear_term = (difference(step, neg, pos) - constant) % MODULUS
    if constant % CUTOFF or linear_term % P**19:
        raise ValueError("wrong archived constant or derivative guard")
    # Evaluating at 0 and 41^12 determines both projected coefficients,
    # including the signed derivative modulo 41^8 from the difference.
    coeff = tuple(value // CUTOFF * pow(factor, -1, PROJECTED) % PROJECTED
                  for value in (constant, linear_term))
    if coeff != (480, P*743 % PROJECTED):
        raise ValueError("wrong transported archived shift")
    print(f"Archived 136-site switch: {coeff[0]} + {coeff[1]}u mod {PROJECTED} in late units.")


def verify():
    sites = [j for j in range(SPAN) if j % P not in ANCHORS]
    base, step = weights(0), weights(BOUNDARY_STEP)
    factor = base[SPAN] // P**5 % PROJECTED
    if len(sites) != 175 or base[SPAN] % P**5 or factor % P == 0:
        raise ValueError("unexpected layer structure")

    verify_anchor_layers(base, set(range(SPAN)) - set(sites))
    for menu in MENUS:
        check_menu(menu, sites, base, step)
    projected = [(intercept, slope) for _, _, intercept, slope, _ in MENUS]

    unit_counts = []
    unoriented_counts = []
    for u in range(PROJECTED):
        units = {(a + u*b) % PROJECTED for a, b in projected if (a + u*b) % P}
        unit_counts.append(len(units))
        unoriented_counts.append(len({min(d, PROJECTED - d) for d in units}))
    if min(unit_counts) != 5 or min(unoriented_counts) != 5:
        raise ValueError("wrong uniform projected support bound")
    print(f"Verified {len(MENUS)} alternative binary menus on {len(sites)} early sites.")
    print(f"At least {min(unoriented_counts)} unit shifts up to sign at every parameter.")
    print(f"The late 328-term normalization rescales projected differences by {factor} modulo {PROJECTED}.")
    here = Path(__file__).parent
    verify_fixed_switch(base, step, factor, sites, here / "erdos404_prime41_size12_early_switch.txt")
    verify_archived_switch(base, step, factor, here / "erdos404_prime41_size11_quadratic_switch.txt")


if __name__ == "__main__":
    verify()
