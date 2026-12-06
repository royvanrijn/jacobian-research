"""Directed constants for the asymmetric spectator family around .995."""
from fractions import Fraction
import json
from pathlib import Path

from flint import arb, ctx

from check_three_cell_aligned_gain_upper_995 import aligned_head


def interval(value):
    """Enclose an exact rational in Arb."""
    return arb(value.numerator) / value.denominator


def single_tail_charge(l, u, tail_survival, eta, tilt):
    eta, alpha = interval(eta), interval(tilt)
    c = (2 * arb.pi() * (interval(Fraction(161, 500)) - eta)).cos()
    dl = 1 - l*l
    L = -interval(tail_survival).log()
    B = 1 - (u*c)**2/alpha
    assert c > 0 and B > 0
    return 2*eta**2*dl*(-(1-alpha)*L/dl).exp()/((1-alpha)*B)


def tiered_tail_charge(l, u, survival):
    """Integrate the five nonzero symmetric Gaussian rectangles."""
    dl, du = 1-l*l, 1-u*u
    bounds = (arb(0), -interval(survival[105]).log(),
              -interval(survival[147]).log(), None)
    width_floor = tuple(map(interval, map(Fraction, (".335", ".3225", ".322"))))
    amplitudes = tuple(map(interval, map(Fraction, ("0", ".212", ".278"))))
    tilts = (".049", ".765", ".137", ".775", ".957")

    def interval_exp(index, decay):
        lower, upper = bounds[index:index+2]
        upper_tail = (-decay*upper).exp() if upper is not None else arb(0)
        return ((-decay*lower).exp()-upper_tail)/decay

    total = arb(0)
    for (i,j), raw in zip(((1,0),(1,1),(2,0),(2,1),(2,2)), tilts, strict=True):
        a = interval(Fraction(raw))
        cap = (arb.pi()*(width_floor[i]+width_floor[j]-amplitudes[i]-amplitudes[j])).cos()
        A, B = (1-a)/dl, (1-(u*cap)**2/a)/dl
        assert cap > 0 and A > 0 and B > 0
        ordered_weight = 1 if i == j else 2
        total += (ordered_weight*(amplitudes[i]+amplitudes[j])**2
                  * interval_exp(i,A)*interval_exp(j,B)/(2*du))
    assert total < interval(Fraction("5.7e-8"))
    return total


def stability_comparison(
    rate, survival, leading, tail_survival, exponent_cut, interval_checks, charge,
):
    centre = interval(rate)
    d = 1 - centre**2
    radial_cut = -interval(tail_survival).log()
    outer_left, outer_right, _ = interval_checks[0]
    aligned_left = Fraction(7606, 10**8)
    aligned_right = Fraction(7604, 10**8)
    for endpoint, aligned_cap in ((outer_left, aligned_left), (outer_right, aligned_right)):
        head, polar_tail = aligned_head(
            interval(endpoint), 4100, 240, survival, leading
        )
        aligned_upper = (head + polar_tail).upper()
        assert aligned_upper < interval(aligned_cap)
        print(f"aligned excess upper at {endpoint}: {aligned_upper}", flush=True)

    base_angular_reserve = interval(Fraction(76523, 10**9))
    exponent_tail = 8 * centre * radial_cut**3 / (9 * d**2)
    mean_exponent = exponent_cut + exponent_tail * arb(-exponent_cut).exp() / base_angular_reserve
    for lo, hi, margin in interval_checks:
        l, u = interval(lo), interval(hi)
        dl, du = 1 - l*l, 1 - u*u
        pi = arb.pi()
        assert 32*pi*du > u*u  # Gaussian score Lipschitz bound below four.
        simplex_curvature_upper = 3 / (2 * pi*pi) * (
            1 / du + pi * u / (du * du.sqrt())
            + pi * u / (8 * (1 - u*u/4)**(arb(3)/2))
        )
        assert simplex_curvature_upper < 500
        asymmetric_cost = charge(l,u)
        left_ratio = (
            l/centre * (d/dl)**2
            * (-2 * radial_cut * (1/(1+l) - 1/(1+centre))).exp()
        )
        right_ratio = (-mean_exponent * d/centre * (u/du - centre/d)).exp()
        left_deficit = (
            left_ratio * base_angular_reserve - asymmetric_cost
            - interval(aligned_left + Fraction(500, 8)*(rate - lo)**2)
        )
        right_deficit = (
            right_ratio * base_angular_reserve - asymmetric_cost
            - interval(aligned_right + Fraction(500, 8)*(hi - rate)**2)
        )
        assert min(left_deficit.lower(), right_deficit.lower()) > interval(margin)
        print(f"interval [{lo}, {hi}]", flush=True)
        print(f"deficit lower bounds {left_deficit.lower()}, {right_deficit.lower()}", flush=True)


def main():
    ctx.prec = 120
    data = json.loads(
        Path(__file__).with_name("three_cell_signed_two_mode_no_go_995.json")
        .read_text(encoding="utf-8")
    )
    survival = tuple(map(Fraction, data["survival"]))
    leading = tuple(map(Fraction, data["single_label_mass"]))
    assert len(leading) == 158 and len(survival) == 159
    assert survival[0] == 1 and survival[-1] == 0
    assert all(0 <= width <= Fraction(89, 250) for width in leading)
    panels = list(zip(survival[:-1], survival[1:], leading, strict=True))
    assert all(lo > hi for lo, hi, _ in panels)
    assert sum((lo - hi) * width for lo, hi, width in panels) == Fraction(1, 3)
    active = [hi for _, hi, _ in panels if hi >= Fraction(17, 125)]
    assert len(active) == 147
    assert min(active) == Fraction(301891389213, 2199023255552)
    assert survival[105] == Fraction(3, 4)
    rate = Fraction(data["rate"])
    assert rate == Fraction(199, 200)

    assert max(leading[:105]) <= Fraction(".330")
    assert max(leading[105:147]) <= Fraction(".355")
    assert max(leading[147:]) <= Fraction(".356")
    eta, tilt = Fraction(11, 40), Fraction(911, 1000)
    assert eta*min(active) > Fraction(377, 10000)
    assert Fraction(".212")*survival[105] == Fraction(".159")
    point = interval(rate)
    head, tail = aligned_head(point, 4100, 240, survival, leading)
    assert head > interval(Fraction("75.22e-6"))
    assert head + tail < interval(Fraction(7604, 10**8))
    assert 3*point.acos()/(2*arb.pi()) < interval(Fraction(1, 20))
    assert 4*arb.pi()*(arb.pi()/2).sqrt() < 16
    fixed_cost = single_tail_charge(point, point, min(active), eta, tilt)
    assert fixed_cost < interval(Fraction(7, 10**8))
    print(f"original tail increase at .995 at most {fixed_cost.upper()}", flush=True)

    def cost_original(l,u):
        return single_tail_charge(l, u, min(active), eta, tilt)

    def cost_tiered(l,u):
        return tiered_tail_charge(l, u, survival)

    stability_comparison(
        rate, survival, leading, min(active), 21,
        (
            (Fraction("0.994988"), Fraction("0.9950011"), Fraction(19, 10**9)),
            (Fraction("0.994990"), Fraction("0.9950006"), Fraction(8, 10**8)),
        ),
        cost_original,
    )
    stability_comparison(
        rate, survival, leading, survival[105], 15,
        ((Fraction("0.994988"), Fraction("0.9950016"), Fraction(30, 10**9)),),
        cost_tiered,
    )


if __name__ == "__main__":
    main()
