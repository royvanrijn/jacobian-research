"""Verify frozen angular, slope and curvature bounds through 3941/5000."""

from fractions import Fraction
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_anchor_signed_strip_slope as signed_slope
import check_three_cell_reflected_chord_to_788 as reflected


LEFT = Fraction(197, 250)
RIGHT = Fraction(3941, 5000)
LOWER_RATE = Fraction(393, 500)
RESERVE = Fraction(1, 200000)
STEP = Fraction(1, 20_000_000)
SLOPE = Fraction(98)


def exact(value):
    return arb(value.numerator)/value.denominator


def angular_extension():
    lower, left, right = map(exact, (LOWER_RATE, LEFT, RIGHT))
    d0, d1, d2 = (1-r*r for r in (lower, left, right))
    narrow, wide = arb(1531)/1000, arb(21)/10
    R = arb(11)/5
    R2 = R*R
    k1_margins = tuple((left/lower).log()+2*(d0/d1).log()
                       +2*R2*(1+K*left/4-d1/d2*(1+K*right/4))
                       for K in (narrow, wide))

    a_cap = arb(5)
    ratio = lower*d1/(left*d0)
    v = arb(3)/16
    k2_discard = ((1+v).log()-ratio.log()+a_cap.log()+1-a_cap
                  +narrow*ratio*a_cap/4+narrow*(left-ratio*left)*R2/2)
    if not (a_cap > 2 and k2_discard < 0 and 1/a_cap-1+narrow*ratio/4 < 0):
        raise ValueError("The high-parameter narrow second loss may be active")

    ymax2 = R2+(a_cap/(2*left*R))**2
    D = d1/d2
    k = right*D/left
    if not (ymax2 > 1 and k*a_cap < arb(200)/39):
        raise ValueError("Unverified second-loss log derivative or radial envelope")
    k2_margin = ((d0/d1).log()-(D-1)*(ymax2-1/D)
                 -(arb(61)/100)*a_cap*(k-1))
    if not (all(m > arb(6)/1000 for m in k1_margins) and k2_margin > arb(29)/1000000):
        raise ValueError("A frozen angular loss no longer bounds the actual loss")
    return k1_margins, k2_margin, k2_discard


def right_slope():
    with patch.multiple(signed_slope, LEFT=LEFT, RIGHT=RIGHT):
        value = signed_slope.bound(panels_per_unit=80)
    if not value < exact(SLOPE):
        raise ValueError(f"Unverified signed-strip slope: {value}")
    return value


def right_chord():
    # Reuse the signed score integration on the new physical row.
    curvature = reflected.curv
    anchor = reflected.reflected_anchor
    square = reflected.sq
    left, right = map(exact, (LEFT, RIGHT))
    u0 = left/(1-square(left)).sqrt()
    u1 = right/(1-square(right)).sqrt()
    u = u0.union(u1)
    data = reflected.initial_row_data(LEFT, LEFT)
    d, kappa, row = data
    scale = (2*d).sqrt()
    limit = exact(Fraction(19, 25))
    core = arb(1)/20
    phi0 = (2*arb.pi()).rsqrt()
    a = u*scale*core
    angular = phi0*exact(Fraction(9, 32))*a + 2*square(phi0)
    near = 4*arb.pi()*square(scale)*core*angular*(kappa*square(core)).exp()/row[0]
    exterior = exact(reflected.flat.EXTERIOR_FLOOR)
    far = reflected.old(u*10*scale, 10*scale)/exterior
    if not (near < limit and far < limit and 10*left > 7 and 3*square(u1) < 5
            and 200*3*square(u.lower())*2*d/8 > 5
            and reflected.flat.flat_row_lower(arb(7)) > exterior):
        raise ValueError("Core, exterior or tail guard failed for the right chord")

    intervals = [Fraction(1, 20) + Fraction(j, 100) for j in range(996)]
    edge = Fraction(1, 20)
    count = 0
    with patch.multiple(reflected, scale=scale, kappa=kappa, row=row, u=u, bar=limit):
        for lo, hi in zip(intervals, intervals[1:]):
            for first, last, bound, _ in reflected.piece(lo, hi):
                a, b = map(Fraction, (first, last))
                if not (a == edge < b and arb(bound) < limit):
                    raise ValueError("Incomplete signed curvature enclosure")
                edge = b
                count += 1
    if edge != 10:
        raise ValueError("Truncated right-chord radial cover")

    with patch.multiple(curvature, RADIAL_BOUNDS=anchor.RADIAL,
                        JOINED_HEAD_BOUND=anchor.ANGULAR):
        curvature.certify_blocks(data, u0, u1, 10_000)
        curvature.check_joint_ratio()
    constant = limit+exact(anchor.ANGULAR)
    charge = constant*square(u1-u0)/2
    if not charge < exact(RESERVE):
        raise ValueError("The relative reserve cannot pay the right chord")
    return charge.upper(), count


def main():
    ctx.prec = 100
    print("Frozen k1, k2 margins and k2 discard", *angular_extension(), flush=True)
    print("Fixed .788 signed-strip slope bound", right_slope(), flush=True)
    margin = RESERVE-SLOPE*STEP
    if not (0 < margin and LEFT+STEP <= RIGHT):
        raise ValueError("The continuation step exhausted its reserve")
    print("Right step", STEP, "leaves reserve", margin, flush=True)
    charge, count = right_chord()
    print("Conditional right chord charge", charge, "radial cells", count, flush=True)


if __name__ == "__main__":
    main()
