"""Exact arithmetic for the quantitative circular recoloring bounds."""

from fractions import Fraction as F
import json
from math import factorial


def atan_bounds(x, terms):
    lower = sum((-1) ** k * x ** (2 * k + 1) / (2 * k + 1) for k in range(2 * terms))
    return lower, lower + x ** (4 * terms + 1) / (4 * terms + 1)


a, b = atan_bounds(F(1, 5), 5)
c, d = atan_bounds(F(1, 239), 3)
pi_lo = 16 * a - 4 * d
pi_hi = 16 * b - 4 * c
assert F("3.14159") < pi_lo < pi_hi < F("3.14160")
e_lo = sum(F(1, factorial(k)) for k in range(10))
assert e_lo > F("2.71828")
phi_hi = F("0.242")
assert 2 * pi_lo * e_lo * phi_hi ** 2 > 1

R = F(1, 8)
r = F("0.0001")
epsilon = F(1, 4) * F("1e-17")
gradient_small = F("1e-9")
regret3_slack = 2 * epsilon / R ** 2 + F(2, 3) * gradient_small / R
margin3 = (1 - 2 * R ** 2) / 3 - phi_hi - F(2, 75) - F(8, 225) - regret3_slack
assert margin3 > F("0.018")

margin_one_sign = 1 - 4 * phi_hi
margin_mixed = F(1, 2) - 4 / pi_lo ** 2
assert margin_one_sign == F("0.032")
assert margin_mixed > F("0.094")

A = 4 * epsilon / r ** 2
B = 2 * gradient_small / r
C = F(4, 3) * r
bounds = list(map(F, ["0.00006325", "0.005963", "0.009238"]))
assert bounds[0] ** 2 > 2 ** 2 * A
assert bounds[1] ** 2 > F(4, 3) ** 2 * B
assert bounds[2] ** 2 > F(4, 5) ** 2 * C
assert sum(bounds) < F("0.015265")
assert F("1.9") ** 2 * pi_lo ** 2 * F("0.45") > 16
assert F("2.55") ** 2 * pi_lo ** 2 / 4 > 16
assert F("2.55") ** 2 > 5
z_mixed = F("1.9") * sum(bounds)
z_single_middle = F("2.55") * sum(bounds)
assert z_mixed < F("0.0291")
assert z_single_middle < F("0.039")
lam = F("0.03")
assert A / lam ** 2 + B / lam + C < F("0.001")
assert F("0.8") - 2 / pi_lo > F("0.16")
z_single_high = lam ** 2

z_s = F("0.013")
assert 800 * (r ** 2 / 2 + 2 * epsilon) / (pi_lo * r) < z_s
regret_pair_error = 4 * epsilon / r ** 2 + F(8, 3) * gradient_small / r + F(16, 15) * r
assert regret_pair_error < F("0.000134")
loss = 2*z_s + 2*r**2 + regret_pair_error
margins = {
    "mixed_pair": margin_mixed - 2*z_mixed - loss,
    "single_sign_middle_pair": F("0.2") - 2*z_single_middle - loss,
    "single_sign_high_pair": margin_one_sign - 2*z_single_high - loss,
    "small_mean_hessian": (1 - 2*r**2)*(1-z_s)**2/2 - F("0.45") - regret_pair_error,
}
assert margins["mixed_pair"] > F("0.009")
assert margins["single_sign_middle_pair"] > F("0.095")
assert margins["single_sign_high_pair"] > F("0.004")
assert margins["small_mean_hessian"] > F("0.036")
gain_pair = F("0.004") * pi_lo * r ** 4 / 8
assert gain_pair > F("1e-19")

print(json.dumps({
    "three_label_margin_lower": float(margin3),
    "mixed_circular_margin_lower": float(margin_mixed),
    "mixed_wrong_quadratic_sign_area_upper": float(z_mixed),
    "single_sign_middle_wrong_quadratic_sign_area_upper": float(z_single_middle),
    "single_sign_high_wrong_quadratic_sign_area_upper": float(z_single_high),
    "spectator_area_upper": float(z_s),
    "paired_normalized_gain_lower": {k: float(v) for k, v in margins.items()},
    "pair_gain_lower": float(gain_pair),
    "checks": "exact rational arithmetic, display rounded"
}, indent=2))
