"""Replay a full-band outer cover for the two-coordinate radial price bound."""

import json
import lzma
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial
from pathlib import Path

import numpy as np
from flint import arb, ctx

from check_three_cell_radial_angular_price_cell import (
    bound_diag, dot_upper, dyad, gamma_strip, poly_at_range, q,
)
from check_three_cell_radial_angular_prices import (
    FIRST, RATIO_ROWS, enclose, laguerre_gram, verify,
)


WIDTH = 144
PANEL_ORDER = 1000
OUTER_RADIUS = Q(1, 125)
ANGLE_ORDER = 9
DIAGONAL_ORDER = 50
POLAR_ORDER = 60
END = Q(16)
RATE = Q(4, 5)
RANK_COEFFICIENT = Q(6781, 10000)
ROW_COEFFICIENT = Q(153, 200)
INPUT = Path(__file__).with_name("three_cell_radial_angular_price_band.json.xz")
SCALE = 2**24
TABLE_SCALE = 2**26


@cache
def width_table(radius, count, diagonal_order, angle_order):
    center = arb(1) / 3
    if radius is None:
        widths = [arb(j) / count for j in range(count + 1)]
        grid = [(i, j, count-i-j) for i in range(count + 1) for j in range(count-i+1)]
        mesh = arb(1) / count
    else:
        half_width = count // 2
        mesh = enclose(radius / half_width)
        widths = [center + j * mesh for j in range(-half_width, half_width + 1)]
        grid = [
            (i, j, 3*half_width-i-j)
            for i in range(count + 1)
            for j in range(max(0, half_width-i), min(count, 3*half_width-i) + 1)
        ]
    response = [[dyad(u-center) for u in widths],
                [dyad((u-center)*(u-center)) for u in widths]]
    for m in range(1, diagonal_order + 1):
        sb = (m*center).sin_pi()
        den = (m*arb.pi())**2
        response.append([dyad(((m*u).sin_pi()*(m*u).sin_pi()-sb*sb)/den)
                         for u in widths])
    for m in range(1, angle_order + 1):
        sb = (m*center).sin_pi()
        response.append([dyad((m*u).sin_pi()-sb) for u in widths])
    return np.array(response, dtype=np.int64).transpose(0, 2, 1), np.array(grid).T, mesh


def width_radius(row, radial_price, angular_price):
    """Enclose all width triples at which the true local support is positive."""
    if not row > 0:
        return None
    pi = arb.pi()
    slope = list(radial_price)
    lipschitz = [abs(x) for x in slope]
    quadratic = arb(0)
    for m, scores in enumerate(angular_price, 1):
        for i, score in enumerate(scores):
            lipschitz[i] += m*pi*abs(score)
            slope[i] -= m*pi*(arb(m)/3).cos_pi()*score
        quadratic += (m*pi)**2 * max(abs(a).upper() for a in scores) / 2
    norm = sum(a*a for a in lipschitz).sqrt()
    ub = (norm / row).upper()
    if row > quadratic:
        common = sum(slope) / 3
        norm = sum((a-common)*(a-common) for a in slope).nonnegative_part().sqrt()
        ub = min(ub, (norm/(row-quadratic)).upper())
    if not ub <= arb(1)/4:
        return None
    radius = Q(1, 4)
    while radius > Q(1, 2**14) and ub <= enclose(radius/2):
        radius /= 2
    return radius


@cache
def prepare_band(rate_lower, rate_upper, edges, row_weight, row_scale, sharp, fine,
                 probe_rate, direction, panel_order, polar_order, diagonal_order):
    schedule = row_weight if isinstance(row_weight, tuple) else ((Q(0), row_weight),)
    assert schedule[0][0] == 0
    assert all(lo < hi for (lo, _), (hi, _) in zip(schedule, schedule[1:]))
    assert all(0 < weight <= 1 for _, weight in schedule)
    rlo, rhi = map(enclose, (rate_lower, rate_upper))
    dmin, dmax = 1-rhi**2, 1-rlo**2
    ends = [arb(0)] + [-enclose(edge).log() for edge in edges[1:-1]] + [None]
    end = enclose(END)
    assert ends[-2] < end
    phi_coeff = [
        sum(enclose(Q(direction[j-1], SCALE))*enclose(probe_rate)**j
            * arb((-1)**k*comb(j, k))/factorial(k) for j in range(max(k, 1), len(direction) + 1))
        for k in range(len(direction) + 1)
    ]
    integrals = [end.gamma_upper(arb(k+1)) for k in range(2*len(phi_coeff)-1)]
    tail_phi = (sum(a*b*integrals[j+k] for j, a in enumerate(phi_coeff)
                    for k, b in enumerate(phi_coeff))*(-end).exp()).sqrt()
    if sharp:
        from check_three_cell_sharp_angular_diagonal import sharp_rows
        lower_rows = [(left, value, near_origin)
                      for left, _, value, near_origin in sharp_rows(rate_lower, fine)]
    else:
        lower_rows = [(Q(0), enclose(Q(6, 25))*enclose(row_scale).sqrt(), True)]
        lower_rows.extend((left/row_scale, enclose(value), False)
                          for left, _, value in RATIO_ROWS)
    rational_nodes = {Q(k*k, panel_order**2): -1 for k in range(1, 4*panel_order + 1)}
    for start, _ in schedule[1:]:
        if start < END:
            rational_nodes.setdefault(start, -1)
    rational_nodes.update({left: i for i, (left, _, _) in enumerate(lower_rows)
                           if 0 < left < END})
    schedule_at = {left: i for i, (left, _) in enumerate(schedule[1:], 1)}
    merged = [(t, -1, i, -1) for i, t in enumerate(ends[:-1])]
    merged.extend((enclose(t), row, -1, schedule_at.get(t, -1))
                  for t, row in rational_nodes.items())
    merged.sort(key=lambda t: float(t[0]))
    assert all(a[0] < b[0] for a, b in zip(merged, merged[1:]))

    gamma_masses = [None]
    gamma_tails = [None]
    gamma_weights = [None]
    for n in range(1, polar_order + 1):
        shape = 1 + arb(n)/2
        gamma_masses.append([gamma_strip(shape, a, b, dmin, dmax)
                             for a, b in zip(ends, ends[1:])])
        gamma_tails.append((end/dmax).gamma_upper(shape, 1))
        gamma_weights.append(
            (dmin*(2*rlo)**n).union(dmax*(2*rhi)**n)*shape.gamma()**2/factorial(n)
        )

    panels = []
    schedule_index = 0
    row_index, step_index = 0, -1
    for (left, row, step, group), (right, _, _, _) in zip(merged, merged[1:]):
        if group >= 0:
            schedule_index = group
        if row >= 0:
            row_index = row
        if step >= 0:
            step_index = step
        assert step_index >= 0
        _, coefficient, near_origin = lower_rows[row_index]
        if near_origin:
            row_lower = coefficient*left.sqrt()
            row_upper = coefficient*right.sqrt()
        else:
            row_lower = row_upper = coefficient
        row_factor = enclose(schedule[schedule_index][1])
        row_cost = row_factor*row_upper
        guard = (1-row_factor)*row_lower
        radial = poly_at_range(phi_coeff, left, right)
        d_bounds = [None] + [bound_diag(n, left, right, rlo, rhi)
                             for n in range(1, polar_order + 1)]
        diagonal = [arb(0)]*diagonal_order
        for n in range(1, diagonal_order + 1):
            for m in range(1+(n%2 == 0), n+1, 2):
                diagonal[m-1] += q(n, m)*d_bounds[n][0]
        panels.append((step_index, (-left).exp()-(-right).exp(), guard,
                       radial, row_cost, diagonal, [h[1] for h in d_bounds[1:]]))
    return panels, gamma_masses, gamma_tails, gamma_weights, tail_phi


def certify_price(args):
    lower, upper, edges, ind, price, row_weight, row_scale, *options = args
    sharp = options[0] if options else False
    fine = options[1] if len(options) > 1 else False
    probe_rate, direction = options[2] if len(options) > 2 else (RATE, FIRST)
    assert not fine or sharp
    default = (216, 2500, POLAR_ORDER, DIAGONAL_ORDER, ANGLE_ORDER) if fine else (
        WIDTH, PANEL_ORDER, POLAR_ORDER, DIAGONAL_ORDER, ANGLE_ORDER
    )
    width_count, panel_order, polar_order, diagonal_order, angle_order = (
        options[3] if len(options) > 3 else default
    )
    assert width_count > 0 and width_count % 6 == 0 and panel_order > 0
    assert 0 < diagonal_order <= polar_order and 0 < angle_order <= polar_order
    # Higher Laguerre degrees need extra precision for the tail square,
    # whose power-basis moment expansion has alternating large terms.
    ctx.prec = 260 if len(direction) > 36 else 120
    assert len(price["eta"]) == len(price["balance"]) == 3
    assert len(price["probes"]) == angle_order
    assert all(len(table) == len(edges)-1 and all(len(row) == 3 for row in table)
               for table in price["probes"])
    eta = [arb(x)/SCALE for x in price["eta"]]
    xi = [arb(x)/SCALE for x in price["balance"]]
    psi = [[[arb(x)/SCALE for x in row] for row in table] for table in price["probes"]]
    panels, weights, tails, gamma_weights, tail_phi = prepare_band(
        lower, upper, edges, row_weight, row_scale, sharp, fine,
        probe_rate, direction, panel_order, polar_order, diagonal_order
    )
    total = (tail_phi*sum(abs(a) for a in eta)
             + (-enclose(END)).exp()*sum(abs(a) for a in xi))*arb(2)/3
    moments = []
    for m, table in enumerate(psi, 1):
        moment = []
        for n in range(m, polar_order + 1, 2):
            mean = [sum(w*a for w, a in zip(weights[n], column)) for column in zip(*table)]
            variance = sum(
                sum(w*(a-mu.mid())*(a-mu.mid()) for w, a in zip(weights[n], column))
                for column, mu in zip(zip(*table), mean)
            )
            factor = q(n, m)/(m*arb.pi())**2
            coefficient = gamma_weights[n]*factor
            total += coefficient*variance
            total += 4*coefficient*tails[n]*sum(abs(a-b) for a, b in zip(table[-1], mean))
            moment.append((n-1, mean, -2*factor))
        moments.append(moment)
    for step, mass, guard, radial, row_cost, diagonal, radial_angles in panels:
        radial_price = [radial*a+b for a, b in zip(eta, xi)]
        response = [[-a, row_cost]+diagonal[:] for a in radial_price]
        bend = [2*row_cost+2*sum(diagonal)]*3
        angular_price = []
        for m, (table, parts) in enumerate(zip(psi, moments), 1):
            angular = [arb(0)]*3
            for n, mean, factor in parts:
                for i, (a, b) in enumerate(zip(table[step], mean)):
                    angular[i] += factor*(a-b)*radial_angles[n]
            angular_price.append(angular)
            for i, coefficient in enumerate(angular):
                response[i].append(coefficient)
                bend[i] += (m*arb.pi())**2 * abs(coefficient)
        radius = width_radius(guard, radial_price, angular_price)
        widths, grid, mesh = width_table(radius, width_count, diagonal_order, angle_order)
        heights = [dot_upper(a, widths) for a in response]
        maximum = arb(int(np.max(sum(a[b] for a, b in zip(heights, grid))))) / TABLE_SCALE**2
        total += (mass*(maximum+sum(bend)*mesh**2/8)).upper()
    num, exp = total.upper().man_exp()
    return ind, Q(int(num))*Q(2)**int(exp)


def energy(vertex):
    x, y = vertex
    return x*x+(y-x)**2+y*y


def subdivide(triangle):
    def midpoint(p, q):
        return tuple((a+b)/2 for a, b in zip(p, q))
    a, b, c = triangle
    u, v, w = midpoint(a, b), midpoint(b, c), midpoint(a, c)
    return (a, u, w), (u, b, v), (w, v, c), (u, v, w)


def verify_tree(slab, prices, results, tau, outer_radius,
                caps=(Q(27147, 100000), Q(12423, 50000))):
    accepted = {path: str(ind) for path, ind in slab["accepted"]}
    near = set(slab["local"])
    assert len(accepted) == len(slab["accepted"])
    assert len(near) == len(slab["local"])
    assert not near.intersection(accepted)
    all_leaves = near.union(accepted)
    prefixes = {leaf[:i] for leaf in all_leaves for i in range(1, len(leaf))}
    assert not prefixes.intersection(all_leaves)
    seen = set()
    worst = Q(-1)
    def visit(path, triangle):
        nonlocal worst
        if path in accepted:
            seen.add(path)
            ind = accepted[path]
            a, b, c = prices[ind]["eta"]
            coeff = [Q(a-b, SCALE), Q(b-c, SCALE)]
            upper_bound = max(
                results[ind]+tau*energy(v)+sum(x*y for x, y in zip(v, coeff))
                for v in triangle
            )
            assert upper_bound < 0, (path, upper_bound)
            worst = max(worst, upper_bound)
        elif path in near:
            seen.add(path)
            assert max(map(energy, triangle)) <= outer_radius**2
        else:
            assert path in prefixes, path
            for k, child in enumerate(subdivide(triangle)):
                visit(path+str(k), child)
    origin = (Q(0), Q(0))
    upper_cap, lower_cap = caps
    assert upper_cap/2 < lower_cap and lower_cap/2 < upper_cap
    edge = (upper_cap, lower_cap)
    visit("0", (origin, (upper_cap, upper_cap/2), edge))
    visit("1", (origin, edge, (lower_cap/2, lower_cap)))
    assert seen == all_leaves
    return worst


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    with lzma.open(INPUT, "rt") as source:
        data = json.load(source)
    edges = tuple(map(Q, data["edges"]))
    assert edges[0] == 1 and edges[-1] == 0
    assert all(a > b for a, b in zip(edges, edges[1:]))
    prices = data["prices"]
    previous = Q(197, 250)
    for slab in data["slabs"]:
        lower, upper = Q(slab["lo"]), Q(slab["hi"])
        assert lower == previous and lower < upper <= Q(401, 500)
        if upper <= RATE:
            row_scale = Q(1)
            row_weight = ROW_COEFFICIENT*(upper/RATE)**2
            tau = RANK_COEFFICIENT*(upper/RATE)**2
            outer_radius = OUTER_RADIUS
        else:
            assert lower == RATE and upper == Q(401, 500)
            ctx.prec = 220
            row_scale = (lower/RATE)**2*(1-RATE**2)/(1-lower**2)
            row_weight = Q(7633, 10000)
            tau = Q(139, 200)
            outer_radius = Q(3, 200)
            gram = laguerre_gram(24, upper, row_scale)
            verify(gram, [(tau, FIRST)], Q(763, 1000), row_weight, upper)
        required = sorted({str(ind) for _, ind in slab["accepted"]})
        jobs = [(lower, upper, edges, ind, prices[ind], row_weight, row_scale) for ind in required]
        if args.workers == 1:
            results = dict(map(certify_price, jobs))
        else:
            with ProcessPoolExecutor(args.workers) as pool:
                results = dict(pool.map(certify_price, jobs))
        bound = verify_tree(slab, prices, results, tau, outer_radius)
        reserve = Q(3, 10**8) if upper <= RATE else Q(445, 10**8)
        assert bound < -reserve, (lower, upper, bound)
        print(f"[{lower}, {upper}] {len(slab['accepted'])} excluded triangles, "
              f"{len(slab['local'])} near triangles, margin {float(-bound):.9g}", flush=True)
        previous = upper
    assert previous == Q(401, 500)


if __name__ == "__main__":
    main()
