"""Verify the wider leading-width family using the directed TA12 reserves."""

from fractions import Fraction as Q
import json
from pathlib import Path

from flint import arb, ctx

from check_three_cell_asymmetric_995_leading import GROUPS, MAX_AMP, interval, split_profile
from check_three_cell_scaled_hermite_chord import simplex_terms


def main():
    ctx.prec = 160
    lo, hi = Q(".99488"), Q(".995016")
    data = json.loads(Path(__file__).with_name("three_cell_signed_two_mode_no_go_995.json").read_text())
    survival = tuple(map(Q, data["survival"]))
    widths = tuple(map(Q, data["single_label_mass"]))
    for block in GROUPS:
        split_profile(survival, widths, (block,))
    assert survival[105] == Q(3, 4)
    assert all(0 <= z <= Q(".356") for z in widths)
    assert min(widths[105:147]) >= Q(".330")
    l, u = interval(lo), interval(hi)
    dl, du = 1 - l*l, 1 - u*u
    radial_start = (arb(4) / 3).log()
    pi = arb.pi()
    amplitude = Q(".01")
    max_move = 200 * MAX_AMP + amplitude
    assert 2 * (Q(".356") + max_move) < 1
    cosine = interval(Q(".805"))
    assert (pi * interval(Q(".330") - max_move)).cos() < cosine
    alpha = interval(Q(".758"))
    a = (1 - alpha) / dl
    b = (1 - u*u*cosine*cosine/alpha) / dl
    assert a > 0 and b > 0
    weight = (-a*radial_start).exp() / (dl*a*b)
    log_gradient = u / (2*pi*du).sqrt()
    assert log_gradient < 4
    oscillation_debit = 10 * Q("1e-6") * amplitude
    # Lower bound for D U(p)[d_k] on the full TA12 band.
    derivatives = tuple(map(Q, ("1.4998e-7", "1.2883e-7", "2.0112e-7")))
    lower_amplitude = Q(21, 2)
    extra = (lower_amplitude - 10) * sum(derivatives)
    bounds = []
    for lam in (lower_amplitude, Q(200)):
        h = interval(lam * MAX_AMP + amplitude)
        cost = interval(extra + (lam-lower_amplitude)*min(derivatives)-oscillation_debit) - h*h*weight
        bounds.append(cost.lower())
    extra_credit = min(bounds)
    assert extra_credit > interval(Q("5e-8"))
    print("Independent leading coefficients: [21/2, 200]")
    print("Fine balanced leading amplitude: .01")
    print("One-tail positive curvature weight:", weight.upper())
    print("Additional credit over ten times the exact directional sum:", extra_credit)

    perimeter = Q(11, 5)
    assert simplex_terms(u)[1] < interval(perimeter**2)
    panel = Q("1e-4")
    core_error = Q("1e-8")
    transfer_reserve = Q("5e-7") - 4 * 4 * perimeter * panel**2 - 2 * core_error
    assert transfer_reserve > Q("1.2e-7")
    print("Remaining reserve after the arbitrary core transfer:", float(transfer_reserve))



if __name__ == "__main__":
    main()
