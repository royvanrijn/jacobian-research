"""Directed exclusion for a reflected pair of exterior minority intervals."""

from collections import Counter
from fractions import Fraction

from flint import arb, ctx


def enclose(value):
    return arb(value.numerator) / value.denominator


def interval(bounds):
    return enclose(bounds[0]).union(enclose(bounds[1]))


def normal_cdf(x):
    return (-x / arb(2).sqrt()).erfc() / 2


def simplex_stability(r):
    return arb(1) / 3 + 3 * ((-r).acos() ** 2 - (r / 2).acos() ** 2) / (
        4 * arb.pi() ** 2
    )


def price_interval(r, stability):
    lower = arb(1) / 4 + 3 * stability / 4 + (1 - r) / 2
    upper = 1 + arb(3) / 2 * (
        arb(1) / 2 + r.asin() / arb.pi() - stability - (1 - r) / 6
    )
    return lower, upper


def check_wall_confinement(rlo, rhi):
    for index in range(512):
        r = interval(
            (rlo + (rhi - rlo) * index / 512, rlo + (rhi - rlo) * (index + 1) / 512)
        )
        lower, upper = price_interval(r, simplex_stability(r))
        if not (lower > arb(17) / 20 and upper < arb(23) / 20):
            raise ValueError(f"Exterior price bound failed at {r}")
    if not (2 * normal_cdf(-2 / arb(39).sqrt()) + normal_cdf(-2 * arb(7).sqrt())
            < arb(17) / 20):
        raise ValueError("The inner wall is not confined")
    if not (2 * (normal_cdf(6 / arb(39).sqrt()) - normal_cdf(-10 / arb(7).sqrt()))
            > arb(23) / 20):
        raise ValueError("The outer wall is not confined")


def exclusion(box):
    _, inner_bounds, outer_bounds = box
    if inner_bounds[0] >= outer_bounds[1]:
        return "order"
    r, a, b = map(interval, box)
    sigma = (1 - r * r).sqrt()
    reflected_at_a = normal_cdf(-(1 + r) * a / sigma) - normal_cdf((-b - r * a) / sigma)
    at_a = (
        2 * (normal_cdf((b - r * a) / sigma) - normal_cdf((1 - r) * a / sigma))
        + reflected_at_a
    )
    at_b = (
        2 * (normal_cdf((1 - r) * b / sigma) - normal_cdf((a - r * b) / sigma))
        + normal_cdf((-a - r * b) / sigma) - normal_cdf(-(1 + r) * b / sigma)
    )
    if not at_a.overlaps(at_b):
        return "stationarity"
    value = at_a.intersection(at_b)
    stability = simplex_stability(r)
    lower, upper = price_interval(r, stability)
    if value < lower or value > upper or lower > upper:
        return "price"
    value = value.intersection(lower.lower().union(upper.upper()))
    mass = normal_cdf(b) - normal_cdf(a)
    max_score = 2 * (2 * normal_cdf((b - a) / (2 * sigma)) - 1) + reflected_at_a
    energy = -arb(1) / 3 + value * (arb(4) / 3 - 4 * mass) + 2 * mass * max_score
    if energy < stability - arb(1) / 1000:
        return "energy"
    return None


def main():
    ctx.prec = 80
    rlo, rhi = Fraction(3, 4), Fraction(19, 20)
    check_wall_confinement(rlo, rhi)
    pending = [((rlo, rhi), (Fraction(0), Fraction(2)), (Fraction(0), Fraction(6)))]
    counts = Counter()
    while pending:
        box = pending.pop()
        reason = exclusion(box)
        if reason is not None:
            counts[reason] += 1
            continue
        widths = [(hi - lo) * scale for (lo, hi), scale in zip(box, (5, 1, 1))]
        axis = max(range(3), key=widths.__getitem__)
        if widths[axis] < Fraction(1, 100000):
            raise ValueError(f"Unresolved exterior box {box}")
        lo, hi = box[axis]
        midpoint = (lo + hi) / 2
        for half in ((lo, midpoint), (midpoint, hi)):
            pending.append(box[:axis] + (half,) + box[axis + 1:])
    print("Symmetric minority islands excluded on", (rlo, rhi), dict(counts), flush=True)


if __name__ == "__main__":
    main()
