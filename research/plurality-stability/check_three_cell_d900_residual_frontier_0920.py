"""Directed relative inner constants and exact D900 residual roots."""

import argparse
import json
from fractions import Fraction as Q
from itertools import product
from math import isqrt

from flint import arb, arb_mat, ctx

from check_three_cell_d900_corner_head_support import clip, physical
from check_three_cell_d900_joint_polytope_benchmark import box_rows
from check_three_cell_sharp_aligned_pair import enclose, gram, positive_pivots


FLOOR = Q("1e-100")
INNER = Q("1e-99")
RADIUS = Q("1e-98")
BREAK = Q(".124")
END = Q(".138")
CAPS = (Q(".142"), Q(".140"))
SLOPES = (Q(1, 2), Q(4, 5), Q(13, 10), Q(2))
GRAM = ((Q("1.885"), Q(".212")), (Q(".212"), Q(".945")))
SHEAR = GRAM[0][1] / GRAM[0][0]
VAR = GRAM[1][1] - GRAM[0][1] ** 2 / GRAM[0][0]
RATIO_SQUARED = VAR * (Q(2000, 39) - 1 / GRAM[0][0])
DIRECTIONS = (
    (1, 0), (0, 1), (-1, 0), (0, -1), (1, 1), (-1, -1),
    (1, -1), (-1, 1), (2, 1), (1, 2), (-2, -1), (-1, -2),
    (2, -1), (1, -2), (-2, 1), (-1, 2),
)


def sqrt_upper(q, denominator=10**8):
    scaled = q * denominator**2
    numerator = isqrt(scaled.numerator // scaled.denominator) + 1
    assert numerator**2 > scaled
    return Q(numerator, denominator)


def verify_inner():
    ctx.prec = 256
    assert 6 * INNER**2 < RADIUS**2 and 0 < FLOOR < INNER
    delta = Q(1, 4000)
    epsilon = Q(1, 10**30)
    for constant, scale, end, energy in ((210, 20, 650, Q("1e-292")),
                                         (84, 13, 420, Q("1e-191"))):
        a = enclose(Q(end, scale))
        r = arb(end).sqrt()
        tail = (scale * (1+r) + scale**2/(2*r)) * (-a).exp()
        middle = enclose(energy / delta**2) * (1+r) * (end-a).exp()
        small = 2*enclose(epsilon).sqrt() + enclose(epsilon + 6*energy/(epsilon*delta**2))
        assert constant*(small+middle+tail) < enclose(Q("4e-5")**2)
        assert enclose(2*Q("1e-17") + energy/(Q("1e-34")*delta**2)) + arb(-end).exp() < enclose(Q("1e-16"))
    b = Q("3e-8")
    mixed = Q("8e-5") + 922*b
    discarded = Q("4e-5") + Q("461.001")*b*b
    assert min(Q(".0005")-mixed/2, Q(".0004")-mixed/2-discarded) > Q(".0002")
    assert Q(".039")/50 - 2*RADIUS**2/Q("1e-191") > Q(".0002")


def verify_gram():
    ctx.prec = 1300
    directions = physical()
    assert len(directions[0]) == len(directions[1])
    assert sum(a*a for a in directions[1]) < Q(9, 2)
    n = len(directions[0])
    majorant = arb_mat([list(map(enclose, row)) for row in GRAM])
    for r in map(Q, (".892", ".905", ".913")):
        G, _ = gram(r, r, n, 4, "reciprocal")
        F = arb_mat([[enclose(x/r**j) for j,x in enumerate(a, 1)] + [arb(0)]*n for a in directions])
        actual = F*G*F.transpose()
        pivot = positive_pivots(majorant-actual)
        print("reciprocal-row Gram", r, "minimum pivot >", pivot.lower().str(10), flush=True)


def verify_anchor_ceiling():
    from check_three_cell_scaled_hermite_chord import simplex_terms

    left, right = map(enclose, (Q(".892"), Q(".920")))
    total = enclose(Q(2, 3))
    anchor = simplex_terms(left)[0]
    assert total*left**4 < anchor < total*left**3
    third = (anchor-total*left**4)/(left**3-left**4)
    fourth = total-third
    for j in range(64):
        rate = (left+(right-left)*j/64).union(left+(right-left)*(j+1)/64)
        assert 3*third*rate**2+4*fourth*rate**3 > simplex_terms(rate)[1]
    ceiling = third*right**3+fourth*right**4-simplex_terms(right)[0]
    assert ceiling < enclose(Q(".020519"))
    print("Band-wide left-anchor gain ceiling", ceiling.upper().str(14), flush=True)


def first_bands():
    yield FLOOR, INNER, CAPS[0]
    low = INNER
    while low < BREAK:
        high = min(16*low, BREAK)
        yield low, high, CAPS[0]
        low = high
    yield BREAK, END, CAPS[1]


def cone_rows(low, high):
    a0 = sqrt_upper(2*(1-low+low*low))
    a1 = sqrt_upper(2*(1-high+high*high))
    b = (a1-a0)/(high-low)
    a = a0-b*low
    for v, w in DIRECTIONS:
        norm = sqrt_upper(RATIO_SQUARED * Q(2, 3)*(v*v+w*w+v*w))
        yield (-norm*a-SHEAR*v, -norm*b-SHEAR*w, Q(v), Q(w)), Q(0)


def roots():
    """H-representations in the original four physical coordinates."""
    bands = tuple(first_bands())
    assert bands[0][0] == FLOOR and bands[-1][1] == END
    assert all(a[1] == b[0] for a, b in zip(bands, bands[1:]))
    for (low, high, cap), (u, v) in product(bands, zip(SLOPES, SLOPES[1:])):
        rect = ((low, high), (Q(0), cap), (-Q(1), Q(1)), (-Q(1), Q(1)))
        first = ((low, Q(0)), (high, Q(0)), (high, cap), (low, cap))
        first = clip(clip(first, (u, Q(-1)), Q(0)), (-v, Q(1)), Q(0))
        if first:
            rows = tuple(box_rows(rect))
            rows += (((u, -Q(1), Q(0), Q(0)), Q(0)), ((-v, Q(1), Q(0), Q(0)), Q(0)))
            rows += tuple(cone_rows(u, v))
            yield dict(first=first, rows=rows, inner=(high <= INNER))


def active_roots():
    """Retain the original root labels and the new inner overlap."""
    floor, cap = Q("3e-9"), Q(".125")
    for index, root in enumerate(roots()):
        if index == 250:
            continue
        first = clip(root["first"], (-Q(1), Q(0)), -floor)
        if first:
            first = clip(first, (Q(0), Q(1)), cap)
        if not first:
            continue
        rows = root["rows"] + (
            ((-Q(1), Q(0), Q(0), Q(0)), -floor),
            ((Q(0), Q(1), Q(0), Q(0)), cap),
        )
        if index == 249:
            y_limit = Q(".0862")
            first = clip(first, (Q(0), Q(1)), y_limit)
            rows += (((Q(0), Q(1), Q(0), Q(0)), y_limit),)
        if first:
            yield dict(index=index, first=first, rows=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    outputs = parser.add_mutually_exclusive_group()
    outputs.add_argument("--json", action="store_true", help="emit the original exact roots as JSON")
    outputs.add_argument("--active-json", action="store_true", help="emit the remaining exact roots as JSON")
    args = parser.parse_args()
    if args.json:
        print(json.dumps(list(roots()), default=str))
        return
    if args.active_json:
        print(json.dumps(list(active_roots()), default=str))
        return
    verify_inner()
    verify_gram()
    verify_anchor_ceiling()
    boxes = tuple(roots())
    certified = sum(r["inner"] for r in boxes)
    assert certified == 3
    assert all(len(r["rows"]) == 26 for r in boxes)
    upper = 2*max(x*x+(y-x)**2+y*y for root in boxes for x,y in root["first"])
    assert upper == Q(".077296")
    print("first bands", len(tuple(first_bands())), "joint roots", len(boxes),
          "original inner marker", certified, "outside original inner marker", len(boxes)-certified)
    print("FB1 uniform gain ceiling on these roots", upper, flush=True)
    active = tuple(active_roots())
    assert tuple(root["index"] for root in active) == tuple(range(228, 250))
    print("remaining joint roots", len(active), "original labels 228 through 249", flush=True)


if __name__ == "__main__":
    main()
