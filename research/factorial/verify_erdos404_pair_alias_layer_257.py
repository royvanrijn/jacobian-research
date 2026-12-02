"""Certify a one-layer primitive Fourier shell with virtual paired weights."""

from collections import defaultdict

p = 257
modulus = p * p
scale = 1 << 40
anchors = {4, 9, 43, 115, 143, 165, 199, 211, 234}
sites = [j for j in range(p) if j not in anchors]


def weights(k, modulus):
    out = [1]
    for j in range(1, p):
        out.append(out[-1] * (j - k * p) % modulus)
    return out


def ceil_ratio(numerator, denominator):
    return (numerator + denominator - 1) // denominator


def exp_upper(numerator, denominator):
    # e^(-x) <= (1+x/1024)^(-1024), with outward integer rounding.
    adjusted = 1024 * denominator
    result = ceil_ratio(scale * adjusted, adjusted + numerator)
    for _ in range(10):
        result = ceil_ratio(result * result, scale)
    return result


def shell_upper(pair_units):
    total = 0
    for a in range(1, p):
        squared = 0
        for unit in pair_units:
            residue = a * unit % p
            squared += min(residue, p - residue) ** 2
        total += exp_upper(squared, modulus)
    return total


unit_weights = weights(0, p)
groups = defaultdict(list)
counts = [1] + [0] * (p - 1)
for j in sites:
    unit = unit_weights[j]
    centered = unit if unit <= p // 2 else unit - p
    groups[abs(centered)].append((j, 1 if centered > 0 else -1))
    counts = [counts[x] + counts[(x - unit) % p] for x in range(p)]

pairs = []
for group in groups.values():
    for left, right in zip(group[::2], group[1::2]):
        pairs.append((left, right))
assert len(pairs) == 94
base_numerator = p * sum(count * count for count in counts)
base_denominator = 1 << (2 * len(sites))
assert base_numerator * 1000 < base_denominator * 1001

worst = (0, 0)
for k in range(p):
    actual = weights(k, modulus)
    pair_units = []
    for (j, sign_j), (i, sign_i) in pairs:
        value = sign_i * actual[i] - sign_j * actual[j]
        assert value % p == 0
        pair_units.append(value // p % p)
    bound = shell_upper(pair_units)
    worst = max(worst, (bound, k))
    assert 5 * bound * base_numerator < scale * base_denominator

print(f"p={p}, {len(sites)} sites, {len(pairs)} same/opposite-unit pairs")
print(f"all {p} ordinary layer positions checked modulo p^2")
print(f"first transfer pC_1={base_numerator / base_denominator:.17g}")
print(f"largest p^2 primitive shell upper bound {(worst[0] / scale) * (base_numerator / base_denominator):.9f} at k={worst[1]}")
