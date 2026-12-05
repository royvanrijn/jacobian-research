"""Directed replay of the actual-partition antipodal tangency cap."""
from flint import arb, ctx

ctx.prec = 100
pi = arb.pi()
slabs = 1024
radial_free_quadratic_cap = arb(27) / 125
B = 3 / (2 * pi)
z_ratio = (
    2 * pi * radial_free_quadratic_cap.sqrt()
    - (18 - 8 * pi ** 2 * radial_free_quadratic_cap).sqrt()
) / 3

for index in range(slabs):
    lower = arb(9) / 10 + arb(index) / (100 * slabs)
    upper = lower + arb(1) / (100 * slabs)
    r = lower.union(upper)
    h2 = 1 - r * r
    h = h2.sqrt()
    g = (1 - r * r / 4).sqrt()
    a = (-r).acos()
    b = (r / 2).acos()
    C = 3 * (a * a - b * b) / (4 * pi * pi)
    S1 = 3 / (2 * pi * pi) * (a / h + b / (2 * g))
    S2 = 3 / (2 * pi * pi) * (
        1 / h2 + a * r / (h2 * h) - 1 / (4 * g * g) + b * r / (8 * g * g * g)
    )
    m = r * S1
    w1_min = (3 * C - m - r * r * B ** 2) / (2 * r)
    assert w1_min > 0, (index, w1_min)
    assert radial_free_quadratic_cap.sqrt() + w1_min * z_ratio / 6 > B, (
        index,
        radial_free_quadratic_cap.sqrt() + w1_min * z_ratio / 6 - B,
    )
    cap = h2 / (8 * r * r) * (r * r * S2 - 3 * m + 3 * C + r * r * radial_free_quadratic_cap)
    assert cap < arb(12) / 125, (index, cap)

print("1024 rate slabs covering [0.90, 0.91]: W2 < 27/125 and tangency cap < 12/125.")
