"""Directed replay of a harmonic quadratic cap with unrestricted radial flux."""
from flint import arb, ctx

ctx.prec = 100
pi = arb.pi()
slabs = 1024
W = arb(217) / 1000
U = arb(4) / 125
B = 3 / (2 * pi)

x = arb(1) / 3 - (2 * U / 3).sqrt()
y = (1 - x) / 2
assert 0 < x < y < arb(1) / 2
assert (2 + 2 * (pi * x).cos() * (pi * y).cos() ** 2) / pi ** 2 < W

aht_ratio = (2 * pi * W.sqrt() - (18 - 8 * pi ** 2 * W).sqrt()) / 3
assert aht_ratio > 0
assert W < B ** 2
centroid_cap = 6 * (B - W.sqrt()) / aht_ratio

for index in range(slabs):
    lower = arb(9) / 10 + arb(index) / (100 * slabs)
    upper = lower + arb(1) / (100 * slabs)
    r = lower.union(upper)
    A = (-r).acos()
    Bangle = (r / 2).acos()
    C = 3 * (A * A - Bangle * Bangle) / (4 * pi * pi)
    derivative = 3 / (2 * pi * pi) * (
        A / (1 - r * r).sqrt() + Bangle / (2 * (1 - r * r / 4).sqrt())
    )
    gap = 3 * C - r * derivative - (2 * r * centroid_cap + r * r * (B ** 2 + U))
    assert gap > arb(7) / 1000, (index, gap)

print("1024 rate slabs covering [0.90, 0.91]: W2harm < 217/1000 at every right contact.")
