'''Directed variation budget for the recorded rational .920 width law.'''
import argparse
import json
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx


def exact(value):
    ratio = Fraction(value)
    return arb(ratio.numerator) / ratio.denominator


def lower_minimum(left, right):
    return min(left.lower(), right.lower())


def derivative_ceiling(rate):
    # Maximize n rate**(n-1) over real n>0, using total nonconstant energy 2/3.
    return exact(2) / (3 * arb(1).exp() * rate * (-rate.log()))


def simplex_derivative(rate):
    return 3 / (2 * arb.pi()**2) * (
        (-rate).acos() / (1-rate**2).sqrt()
        + (rate/2).acos() / (2*(1-rate**2/4).sqrt())
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path(
        "research/plurality-stability/three_cell_d900_width_graph_obstruction_0920.json"))
    args = parser.parse_args()
    ctx.prec = 160
    raw = json.loads(args.input.read_text())
    assert Fraction(raw["rate"]) == Fraction(23, 25)
    rates = tuple(map(exact, ("223/250", "116/125", "99/100")))
    low, high, extended = rates
    edge = list(map(Fraction, raw["edges"]))
    assert edge[0] == 1 and edge[-1] == 0
    assert all(upper > lower for upper, lower in zip(edge, edge[1:]))
    law = [tuple((Fraction(w), tuple(map(Fraction, p))) for w,p in items)
           for items in raw["laws"]]
    assert len(law) == len(edge)-1
    assert all(items and sum(w for w,_ in items) == 1 for items in law)
    assert all(w > 0 and len(p) == 3 and min(p) >= 0 and sum(p) == 1
               for items in law for w,p in items)
    mu = [tuple(sum(w*p[k] for w,p in items) for k in range(3)) for items in law]
    variances = [
        sum(w*sum((a-b)**2 for a,b in zip(p,m,strict=True)) for w,p in items)
        for items,m in zip(law,mu,strict=True)
    ]
    panel_mass = [a-b for a,b in zip(edge,edge[1:])]
    assert all(sum(w*m[k] for w,m in zip(panel_mass,mu,strict=True)) == Fraction(1,3)
               for k in range(3))
    radius = [arb(0)] + [(-2*exact(e).log()).sqrt() for e in edge[1:-1]] + [None]
    radial = arb(0)
    radial_central = arb(0)
    dilation = arb(0)
    weighted_dilation = arb(0)
    kappa_lower = low**2/(1-low**2)
    for j in range(1,len(law)-1):
        a,b = radius[j:j+2]
        endpoint = lower_minimum(a*exact(edge[j]), b*exact(edge[j+1]))
        v = 2*endpoint*exact(variances[j])
        radial += v
        dilation += a*v
        h_lower = (1-(-kappa_lower*b**2/2).exp())/(b*b)
        weighted_dilation += a*h_lower*v
        if a >= exact("2/5") and b <= exact("13/10"):
            radial_central += v

    global_slope = derivative_ceiling(extended)
    medium_slope = derivative_ceiling(high)
    contact_slope = simplex_derivative(high)
    weighted_lower = low*weighted_dilation**2
    weighted_upper = (high**2/(4*(1-high**2)))*high*medium_slope
    assert radial > exact("4.99")
    assert radial_central > exact("3.16")
    assert global_slope.sqrt() < exact("4.97")
    assert medium_slope.sqrt() < exact("1.89")
    assert contact_slope.sqrt() < exact("1.105")
    assert low*dilation**2 > exact("27.82")
    assert weighted_lower > exact("12.13")
    assert weighted_upper < exact("5.10")
    print("radial variation lower:", radial, "central only:", radial_central)
    print("all-maximizer perimeter ceilings at .928 and .990:",
          medium_slope.sqrt(), global_slope.sqrt())
    print("right-contact perimeter ceiling at .928:", contact_slope.sqrt())
    print("dilation and weighted dilation lower across [.892,.928]:",
          low*dilation**2, weighted_lower)
    print("all-maximizer weighted dilation ceiling across [.892,.928]:", weighted_upper)


if __name__ == "__main__":
    main()
