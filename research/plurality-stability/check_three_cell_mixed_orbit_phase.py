"""Directed posterior margins for the common mixed-orbit phase test."""

from flint import arb, ctx


def tail(a):
    return (a / arb(2).sqrt()).erfc() / 2


def main():
    ctx.prec = 100
    r = arb(9) / 10
    mean = arb(11) / 5 * r.sqrt()
    deviation = (1 - r).sqrt()
    view_angle = arb.pi() / 180
    normal_depth = mean * (arb.pi() / 9 - view_angle).sin()
    outer_cut = (2 * arb(3).log()).sqrt()
    wedge_miss = 2 * tail(normal_depth / deviation)
    outer_miss = tail((mean * view_angle.cos() - outer_cut) / deviation)
    miss = wedge_miss + outer_miss
    assert wedge_miss < arb(3165424) / 10**8
    assert miss < arb(5963) / 10**5
    lower_reverse = (1 - 3 * miss) / (2 * arb(3).sqrt())
    assert lower_reverse > arb(2370) / 10**4

    small_invariant = arb(1) / 100
    assert lower_reverse - small_invariant > arb(2270) / 10**4
    # Conditional Gram feasibility for the independently realized pair.
    mass_lower = (1 - wedge_miss) / 3
    product_lower = (1 - 2 * wedge_miss) / 3
    left = mass_lower * lower_reverse**2 - 2 * small_invariant / (3 * arb(3).sqrt())
    right = arb(1) / 9 - product_lower**2
    assert left > arb(1428) / 10**5 and right < arb(1363) / 10**5
    assert left > right
    print("Conditional miss upper", miss, "wrong palette mass upper", wedge_miss)
    print("Separate reverse score lower", lower_reverse)
    print("Gram left lower and right upper", left, right)


if __name__ == "__main__":
    main()
