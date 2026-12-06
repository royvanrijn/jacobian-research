"""Directed arc majorant on a balanced L2 width neighborhood of the D900 anchor."""
import json
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

from flint import arb, ctx


DEPTH = 115
SUBDIVISIONS = 64
SLABS = ("0.892", "0.898", "0.904", "0.910", "0.916", "0.920", "0.925")
PROFILE = Path(__file__).with_name("three_cell_d900_angular_radial_localization_0920.json")


def a(x):
    return arb(x.numerator) / x.denominator if isinstance(x, Q) else arb(x)


def profile():
    packet = json.loads(PROFILE.read_text())
    knots = list(map(Q, packet["survival_knots"]))
    widths = [tuple(map(Q, row)) for row in packet["width_knots"]]
    assert knots == [Q(j, 12) for j in range(13)]
    assert len(widths) == len(knots)
    assert all(min(row) >= 0 and sum(row) == 1 for row in widths)
    assert all(sum((u[i]+v[i])/24 for u, v in zip(widths, widths[1:])) == Q(1, 3)
               for i in range(3))
    return widths


def panels(widths):
    values = []
    for u, v in zip(widths, widths[1:]):
        for panel in range(SUBDIVISIONS):
            endpoint = [tuple(x+(y-x)*Q(k, SUBDIVISIONS) for x, y in zip(u, v, strict=True))
                        for k in (panel, panel+1)]
            values.append(tuple(a(x).union(a(y)) for x, y in zip(*endpoint, strict=True)))
    return values


def simplex(rate):
    p = arb.pi()
    return arb(1)/3+3*((-rate).acos()**2-(rate/2).acos()**2)/(4*p*p)


def arc_head(rate, table):
    d = 1-rate*rate
    p = arb.pi()
    coordinates = [None]
    coordinates.extend((-a(Q(j, len(table))).log()/d) for j in range(1, len(table)+1))
    # angular mode m on one label is sin(pi*m*width)/(pi*m), including its sign.
    coeff = [table]
    for m in range(1, DEPTH+1):
        angle = p*m
        coeff.append([tuple((angle*x).sin()/angle for x in row) for row in table])
    factorials = [factorial(i) for i in range(DEPTH+1)]
    total = arb(0)
    for n in range(DEPTH+1):
        shape = 1+arb(n)/2
        gamma = shape.gamma()
        # The radial tilt is Gamma(shape, scale d). A survival panel
        # y in [j/M,(j+1)/M] maps to the reversed t interval.
        cdf = [arb(1)]
        cdf.extend(x.gamma_lower(shape)/gamma for x in coordinates[1:])
        probabilities = [(x-y).max(0) for x, y in zip(cdf, cdf[1:])]
        subtotal = arb(0)
        for m in range(n % 2, n+1, 2):
            moments = [sum((prob*row[i] for prob, row in zip(probabilities, coeff[m], strict=True)), arb(0))
                       for i in range(3)]
            energy = sum(x**2 for x in moments)
            weight = gamma**2/(arb(factorials[(n-m)//2])*factorials[(n+m)//2])
            subtotal += (2 if m else 1)*weight*energy
        total += d*rate**n*subtotal
    return total+(1+rate)*rate**(DEPTH+1)


def main():
    ctx.prec = 100
    widths = profile()
    table = panels(widths)
    # The arc indicators have ordinary mass 1/3 and total squared norm 1,
    # even if arcs with different labels overlap.
    debit = arb(3).sqrt()/200
    rates = list(map(a, SLABS))
    for lo, hi in zip(rates, rates[1:]):
        upper = arc_head(hi, table).upper()
        margin = simplex(lo)-upper-debit
        print("D900 width neighborhood",lo.mid(),hi.mid(), "upper",upper, "margin",margin.lower(),flush=True)
        assert margin > arb(".00171"), margin
    center = [tuple(x-Q(1,3) for x in row) for row in widths]
    norm = sum(sum(x*x+x*y+y*y for x,y in zip(u,v,strict=True))/36
               for u,v in zip(center,center[1:]))
    assert norm == Q(97122420352086273349, 747093134985236840448)
    print("Centered reference second moment", str(norm), float(norm))


if __name__ == "__main__":
    main()
