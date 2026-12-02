#!/usr/bin/env python3
"""Verify the earlier two-mask reservoir for the depth-twelve split."""

P, N, W = 41, 41**12, 18*41
M = P**29
weights = [1]
for j in range(1, W):
    weights.append(weights[-1] * (N-W+j) % M)
anchors = {0, 2, 3, 4, 5, 10}
for ell in range(7):
    available = [weights[ell*P+off] for off in anchors]
    assert all(x % P**ell == 0 for x in available)
    support = {0}
    for x in available:
        digit = x // P**ell % P
        support |= {(y+digit)%P for y in support}
    assert len(support) == P
assert weights[7*P] % P**7 == 0 and weights[7*P] % P**8
masks = (int('8101140103882c08408184010a0080000c02a800033820c8a0a02c10400048040340000', 16),
         int('1088000600014072b1040914c082021a00600000040059300002130e241804500824902', 16))
sums = []
for mask in masks:
    assert mask >> (7*P) == 0
    sites = [j for j in range(7*P) if mask >> j & 1]
    assert all(j%P not in anchors for j in sites)
    sums.append(sum(weights[j] for j in sites) % M)
assert sums[0] % P**25 == sums[1] % P**25
assert sums[0] != sums[1]
relative = tuple((value - sums[0]) // P**25 % P**4 for value in sums)
assert relative == (0, 1_908_196)
cut = P**25
coefficients = [(1, 0, 0)]
for j in range(1, 7 * P):
    a, b, c = coefficients[-1]
    d = j - W
    coefficients.append((d * a % cut, (a + d * b) % cut, (b + d * c) % cut))
a, b, c = (sum(((masks[1] >> j & 1) - (masks[0] >> j & 1)) * coefficient[k]
               for j, coefficient in enumerate(coefficients)) % cut for k in range(3))
assert a % P**12 == 0 and a % P**13 != 0 and b % P != 0
assert (a + P**12 * b + P**24 * c) % cut == 0
print('Early allocation leaves all anchors and the last 11p sites free.')
print('B support 2, common lower class', sums[0] % P**25, ', relative shifts',
      relative, 'in W738 window units.')
for k in range(1, 5):
    pair_collisions = sum(x % P**k == y % P**k for x in relative for y in relative)
    assert pair_collisions == 2
    print(f'B conditional C_{k} = {pair_collisions}/4')
