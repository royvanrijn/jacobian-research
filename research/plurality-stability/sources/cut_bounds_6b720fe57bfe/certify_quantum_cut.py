#!/usr/bin/env python3
"""Exact rational certificate for the 20-mode Collatz bound.

Only the Python standard library is used.  Every square root is replaced by
an exact rational upper bound with denominator 10**60; all later operations
are performed with fractions.Fraction.
"""

from fractions import Fraction as F
from math import factorial, isqrt


ETA = F(5843, 10000)
DEN = 10**60
V = [
    F(x)
    for x in """
1.000000000000 0.256858556823 0.097396033098 0.043379992735
0.020897660126 0.010513466380 0.005433117499 0.002859305346
0.001524852414 0.000821489732 0.000446145076 0.000243896114
0.000134063610 0.000074033654 0.000041046277 0.000022835796
0.000012742970 0.000007129915 0.000003998799 0.000002247496
""".split()
]


def sqrt_upper(x: F) -> F:
    """Return k/DEN >= sqrt(x), with k minimal and the claim exact."""
    target = x.numerator * DEN * DEN
    q = x.denominator
    k = isqrt(target // q)
    while k * k * q < target:
        k += 1
    while (k - 1) * (k - 1) * q >= target:
        k -= 1
    return F(k, DEN)


def s_squared(n: int) -> F:
    # n!/(3/2)_n = 4^n(n!)^2/(2n+1)!.
    return F(4**n * factorial(n) ** 2, factorial(2 * n + 1))


def c(m: int) -> F:
    # (1/2)_m/m! = binom(2m,m)/4^m.
    return F(factorial(2 * m), 4**m * factorial(m) ** 2)


def ceil_decimal(x: F, places: int) -> str:
    scale = 10**places
    k = (x.numerator * scale + x.denominator - 1) // x.denominator
    return f"{k // scale}.{k % scale:0{places}d}"


sqrt_one_minus_eta2 = sqrt_upper(1 - ETA * ETA)
s_upper = [F(0)] + [sqrt_upper(s_squared(n)) for n in range(1, 21)]

ratios = []
for i in range(1, 21):
    row_dot_v = F(0)
    for j in range(1, 21):
        convolution = sum(
            (c(i - k) * c(j - k) for k in range(min(i, j) + 1)), F(0)
        )
        entry_upper = (
            F(3, 2)
            * sqrt_one_minus_eta2
            * ETA ** (i + j - 1)
            * s_upper[i]
            * s_upper[j]
            * convolution
        )
        if i == j:
            entry_upper += ETA ** (2 * i)
        row_dot_v += entry_upper * V[j - 1]
    ratios.append(row_dot_v / V[i - 1])

max_ratio = max(ratios)
max_row = ratios.index(max_ratio) + 1
assert max_ratio < F(986731, 10**6)

q = ETA * ETA
sum_q = q**21 / (1 - q)
sum_j_plus_one_q = q**21 * (22 - 21 * q) / (1 - q) ** 2
kappa_upper = F(3, 2) * sqrt_one_minus_eta2 / ETA
tail_upper = sum_q + kappa_upper * sum_j_plus_one_q
assert tail_upper < F(115, 10**10)  # 1.150e-8
assert F(986731, 10**6) + tail_upper < F(986732, 10**6)

for i, ratio in enumerate(ratios, 1):
    print(f"row {i:2d}: {ceil_decimal(ratio, 12)}")
print(f"max row: {max_row}")
print(f"max upper ratio: {ceil_decimal(max_ratio, 15)}")
print(f"tail upper bound: {ceil_decimal(tail_upper, 20)}")
print("CERTIFIED: ||A_eta|| <= ||V_eta|| < 0.986732 < 0.987")
