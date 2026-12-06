"""Replay the numerical guards and exterior reserve for the .892 right continuation."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import cache
import json

from flint import arb, ctx

import check_three_cell_d900_exterior_0892 as ext
import check_three_cell_d900_partial_inner_0892 as inner
from check_three_cell_d900_inner_0890 import verify_scalar
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import simplex_terms


LEFT = Q(".892")
RIGHT = Q(".89200002")
BOUND = Q(".893")
SMALL = Q(".006")
C = Q(".90367763")
TAU = Q(".64")
EXTERIOR_RESERVE = Q("5e-7")


def verify_transport():
    ctx.prec = 220
    row = verify_scalar(inner.probe(), Q(".888"), LEFT, C, TAU)
    for lower, upper, diagonal, origin in row:
        width = (enclose(min(1, upper)).sqrt()
                 if upper is not None and not origin else arb(1))
        assert diagonal > width / 5, (lower, upper, diagonal)
    # Derivative of the angular regret. These are maxima of elementary
    # exponential monomials on A >= 0.
    phi = 1 / (2 * arb.pi()).sqrt()
    e = arb(1).exp()

    def peak(power, decay):
        peak2 = enclose(Q(power, 2) / decay)
        return (peak2 / e)**enclose(Q(power, 2))

    small = phi * (1 + peak(2, Q(3, 8))) + phi**2 * peak(1, Q(1, 2))
    large = phi * (peak(1, Q(3, 8)) + peak(3, Q(3, 8))) + phi**2 * peak(2, Q(1, 2))
    rate = enclose(LEFT).union(enclose(BOUND))
    assert 2 * max((arb(2).sqrt() * small).upper(), large.upper()) / (1-rate**2)**enclose(Q(3, 2)) < 80
    # Quadratic derivative and weighted Gaussian row sum.
    s = enclose(Q(".92"))
    assert 1 / (e * enclose(LEFT) * (s / enclose(BOUND)).log()) < 16
    d = 1 - s**2
    H = (1 - d / 2) / d
    D = d / (4 * (1 - d / 2))
    assert 2 / d * ((arb.pi() / H).sqrt() * (1 + 1 / (2 * D * e).sqrt()) + 1 / H) < 36
    assert 80 * arb.pi() + 16 * 36 < 1000
    assert 2 / (3 * e * enclose(BOUND) * (-enclose(BOUND).log())) - simplex_terms(rate)[1] < 2
    # Mix the inherited small-moment endpoint reserve and the radial row.
    reserve = Q(".0094")
    assert Q(".99") * reserve > Q(".01") * TAU
    assert Q(".01") * (1 - C) / 5 > 1000 * (RIGHT - LEFT)
    assert EXTERIOR_RESERVE > 2 * (RIGHT - LEFT)


def verify_inner_endpoint_reserves():
    # The quadratures for these input reserves belong to the inherited
    # inner theorem. Here we recheck their exact coverage and transport.
    data = json.loads(inner.DATA.read_text())
    assert Q(data["rate"]) == LEFT and Q(data["radius"]) == inner.RADIUS
    ball = data["ball"]
    assert tuple(map(Q, ball["bounds"])) == (0, SMALL)
    assert Q(ball["reserve"]) >= Q(".0094")
    records = [(tuple(map(Q, z["bounds"])), tuple(map(Q, z.get("sector") or (0, 1))),
                Q(z["reserve"])) for z in data["point"]]
    widths = sorted({SMALL, inner.RADIUS} |
                    {p for bounds, _, _ in records for p in bounds if SMALL < p < inner.RADIUS})
    angles = sorted({Q(0), Q(1)} | {p for _, sector, _ in records for p in sector})
    minimum = Q(1)
    for a, b in zip(widths[:-1], widths[1:], strict=True):
        for x, y in zip(angles[:-1], angles[1:], strict=True):
            best = max(v for (l, h), (lo, hi), v in records if l <= a < b <= h and lo <= x < y <= hi)
            minimum = min(minimum, best * a**2)
    assert minimum > Q("5e-8") > 2 * (RIGHT - LEFT)
    print("Small and annular numerical guards verified. Annular reserve:", float(minimum), flush=True)


def verify_exterior_endpoint(data, prices):
    a = ext.ancestor
    a.old_full.R2 = a.RAD**2
    a.verify_quadratic_cap()
    a.verify_quantile_caps(a.DIRECTION, a.REF, *map(Q, [*a.old_full.E["thresholds"], *a.old_full.E["caps"]]))
    assert tuple(map(Q, (data["left"], data["target"], data["later"]))) == (a.LEFT, LEFT, LEFT)
    assert Q(data["inner_radius"]) == inner.RADIUS == a.RAD
    rad2 = a.RAD**2
    local = set(data["inner"])
    outer = {path: right for path, _, right, *_ in data["outer"]}
    assert len(outer) == len(data["outer"]) and len(local) == len(data["inner"])
    assert local.isdisjoint(outer)
    leaves = local | outer.keys()
    ancestors = {path[:j] for path in leaves for j in range(1, len(path))}
    assert not ancestors & leaves
    seen = set()
    minimum = Q(1)
    circle_roots = cache(a.old_full.circle_roots)

    def visit(path, triangle):
        nonlocal minimum
        if path in ancestors:
            for index, child in enumerate(a.subdivide(triangle)):
                visit(path + str(index), child)
            return
        assert path in leaves and path not in seen
        seen.add(path)
        if path in local:
            assert max(map(a.energy, triangle)) <= rad2
            return
        boundary = [(point, a.energy(point)) for point in triangle if a.energy(point) >= rad2]
        assert boundary
        if len(boundary) < len(triangle):
            for x, y in zip(triangle, triangle[1:] + triangle[:1], strict=True):
                for x0, y0, x1, y1 in circle_roots(x, y):
                    boundary.extend(((u, v), rad2) for u in (x0, x1) for v in (y0, y1))
        right = outer[path]
        rate, index = (LEFT, right) if isinstance(right, int) else (Q(right[0]), right[1])
        assert rate == LEFT
        intercept, tau, eta = prices[index]
        assert tau > 0
        upper = max(intercept + tau * e + sum(x * y for x, y in zip(eta, a.label(p), strict=True))
                    for p, e in boundary)
        minimum = min(minimum, -upper)
        assert -upper > EXTERIOR_RESERVE, (path, upper)

    U, V = a.CAPS
    origin = (Q(0), Q(0))
    visit("0", (origin, (U, U/2), (U, V)))
    visit("1", (origin, (U, V), (V/2, V)))
    assert seen == leaves
    print("Complete exterior point cover:", len(outer), "leaves. Reserve:", float(minimum), flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--guards-only", action="store_true")
    args = parser.parse_args()
    verify_transport()
    verify_inner_endpoint_reserves()
    if args.guards_only:
        return
    a = ext.ancestor
    data = a.load(ext.INPUT)
    jobs = [(LEFT, template) for template in data["raw"]]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        constants = list(pool.map(a.evaluate, jobs))
    prices = a.old_full.make_price_bank(LEFT, data["raw"], constants, data["recipes"])
    verify_exterior_endpoint(data, prices)
    print("Unrestricted right continuation through", float(RIGHT), flush=True)


if __name__ == "__main__":
    main()
