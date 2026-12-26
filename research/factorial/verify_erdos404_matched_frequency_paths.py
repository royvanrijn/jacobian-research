#!/usr/bin/env python3
"""Check matched frequency cuts on binary factorial sums at small boundaries."""

from collections import Counter
from math import gcd, isqrt

from verify_erdos404_frequency_tree import SCALE, masks, require, roots


P = 5
Q = P**5
COARSE = P**3
FINE = Q // COARSE
MODS = (P**3, P**4, Q)
K = 2
V = MODS[0]**K


def build(unit):
    """Three layers, two pool sites and one terminal section paid last."""
    n = P**3 * unit
    w, weights = 1, []
    for i in range(n-3*P, n):
        weights.append(w)
        w = w*(i+1) % Q
    pool = weights[10:12]
    require(all(Q//gcd(w, Q) == MODS[0] for w in pool), "pool orders")
    section = {}
    for z in masks(weights[12:], Q):
        section.setdefault(z % COARSE, z)
    require(set(section) == set(range(0, COARSE, P**2)), "section")
    early = masks(weights[:10], Q)
    counts = Counter(z % P**2 for z in early)
    require(len(counts) == P**2 and len(set(counts.values())) > 1, "nonuniform match")
    law = Counter((z+x) % Q for z in early for x in section.values())
    support = set(masks(weights, Q))
    shifts = masks(pool, Q)
    require(all((z+x) % Q in support for z in law for x in shifts), "legality")
    return law, shifts, sorted(set(range(Q))-support)


def vanishes(poly):
    # Phi_(5^5)(x) = 1 + x^625 + ... + x^2500.
    block = Q//P
    return all(poly[i] == poly[i % block] for i in range(block, Q))


def exact_cut(law, shifts, y, denominator):
    """Test a genuinely mixed cut as polynomials in a primitive Q-th root."""
    # For each root frequency, stop immediately, after one lift or after two.
    cut = []
    for v in range(MODS[0]):
        if v % FINE:
            mod = MODS[v % 3]
            cut.extend((k, Q//mod) for k in range(v, mod, MODS[0]))
    require(sum(h for _, h in cut) == Q-COARSE, "cut size")
    # Group lifts of several single nodes independently, checking (1).
    for mod in MODS[:-1]:
        h = Q//mod
        for v in (1, 5, mod-1):
            poly = [0]*Q
            for z, count in law.items():
                for k in range(v, Q, mod):
                    poly[k*(z-y) % Q] += count
                if (z-y) % h == 0:
                    poly[v*(z-y) % Q] -= h*count
            require(vanishes(poly), "matched projection")
    # Compute the shifted sum for the entire cut, before taking absolute values.
    by_depth = {h: [(z-y, count*h) for z, count in law.items() if (z-y) % h == 0]
                for h in (1, P, P**2)}
    for shift in shifts:
        poly = [0]*Q
        for v, h in cut:
            for d, c in by_depth[h]:
                poly[v*(d+shift) % Q] += c
        poly[0] += denominator - Q*law[(y-shift) % Q]
        require(vanishes(poly), "translated inversion through mixed cut")

def check_capacity(law, y, denominator, table):
    """Integer lower enclosures for (3), dropping nodes below 1/(2VQ)."""
    # All node magnitudes use the same denominator. Error in either complex
    # value before division is at most four units per weighted root.
    norm = denominator*SCALE
    cap = {}
    counts = []
    for mod in reversed(MODS):
        h = Q//mod
        terms = [(z-y, c*h) for z, c in law.items() if (z-y) % h == 0]
        error = 4*sum(c for _, c in terms)
        new = {}
        for v in range(mod):
            if v % FINE == 0:
                continue
            re = im = 0
            for d, c in terms:
                x, z = table[v*d % Q]
                re += x*c
                im += z*c
            lo = max(0, isqrt(re**2+im**2)-error)
            # Ignore all nodes whose lower bound does not certify survival.
            if lo*2*V*Q <= norm:
                continue
            # Capacities are scaled by (K+1)*norm.
            limit = min(norm, (K+1)*2*V*lo)
            if mod != Q:
                limit = min(limit, sum(cap.get(k, 0) for k in range(v, P*mod, mod)))
            if limit:
                new[v] = limit
        cap = new
        counts.append(len(cap))
    require(sum(cap.values()) >= (K+1)*norm, "surviving capacity")
    return list(reversed(counts))


def main():
    table = roots(Q)
    for unit, missing in ((1, 4), (5, 0), (11, 6), (25, 0)):
        law, shifts, holes = build(unit)
        require(len(holes) == missing, "independent all-mask count")
        y = holes[0] if holes else 134
        mass = Counter()
        for z, count in law.items():
            mass[z % COARSE] += COARSE*count
        den = mass[y % COARSE]
        require(den > 0 and all(mass[(y-x) % COARSE] == den for x in shifts),
                "common coarse normalization")
        exact_cut(law, shifts, y, den)
        paths = check_capacity(law, y, den, table) if holes else None
        print(f"N={P**3*unit} missing={missing} target={y} mixed_cut=exact "
              f"surviving_nodes={paths}")


if __name__ == "__main__":
    main()
