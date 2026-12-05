"""Directed conditioned-pair comparison for balanced annular width profiles."""

from fractions import Fraction
import json
from pathlib import Path

from flint import arb, arb_mat, ctx

from check_three_cell_aligned_pair_midpoint import cosine_weights
from check_three_cell_individual_phase_projection import probe_polynomial
from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_phase_rate_transport import simplex
from check_three_cell_radial_angular_prices import enclose, moments
from check_three_cell_radial_flux_impurity import label_energy_at_nineteen_twentieths
from check_three_cell_sharp_aligned_pair import WITNESSES

INPUT = Path(__file__).with_name("three_cell_conditioned_pair_widths.json")
CONTINUOUS = Path(__file__).with_name("three_cell_continuous_pair_widths.json")
RATE = Fraction(19, 20)
PANELS = 24
GRID = 12
DEGREE = 320
HARMONIC = 48


def radial_tables(rate):
    d = 1 - rate**2
    survival = []
    for edge in range(PANELS, -1, -1):
        if edge:
            x = -enclose(Fraction(edge, PANELS)).log() / d
            survival.append([(-x).exp(), *gamma_survival(x, DEGREE)])
        else:
            survival.append([arb(0)] * (DEGREE + 1))
    masses = arb_mat(
        DEGREE + 1,
        PANELS,
        [lo[n] - hi[n] for n in range(DEGREE + 1)
         for lo, hi in zip(survival, survival[1:])],
    )
    weights = [d, d * rate * arb.pi() / 2]
    for n in range(2, DEGREE + 1):
        weights.append(weights[n - 2] * rate**2 * n / (n - 1))
    coeff = [[arb(0)] * (DEGREE + 1) for _ in range(HARMONIC + 1)]
    tail = (1 + rate) * rate ** (DEGREE + 1)
    for n, weight in enumerate(weights):
        for m, binomial in cosine_weights(n):
            value = weight * enclose(binomial)
            if m > HARMONIC:
                # The coefficient for this first omitted angular order is
                # twice its polar eigenvalue weight.
                tail += value / 2
                break
            if m:
                value /= (m * arb.pi())**2
            coeff[m][n] = value
    head = []
    for m, values in enumerate(coeff):
        head.append(
            masses.transpose() * arb_mat(
                DEGREE + 1, PANELS,
                [values[n] * masses[n, a] for n in range(DEGREE + 1)
                 for a in range(PANELS)]
            )
        )
    return head, tail


def spectral_probe():
    bank = json.loads(WITNESSES.read_text())
    entry = next(x for x in bank["checks"]
                 if Fraction(x["lower"]) == RATE == Fraction(x["upper"]))
    polynomial, _ = probe_polynomial(entry)
    probes = []
    for a in range(PANELS):
        lo = enclose(Fraction(PANELS - a, PANELS))
        hi = enclose(Fraction(PANELS - a - 1, PANELS))
        x = (-lo.log()).sqrt()
        y = (-hi.log()).sqrt() if a != PANELS - 1 else None
        radial = moments(arb(1), x, y, polynomial.degree() + 1)
        probes.append(sum(c * w for c, w in zip(polynomial.coeffs(), radial[1:], strict=True)))
    return probes


def features(sizes):
    return [sizes, *[[arb.sin_pi(m * x) for x in sizes]
                     for m in range(1, HARMONIC + 1)]]


def certificate(record, kernels, tail, probes):
    scale = record["scale"]
    assert isinstance(scale, int) and scale > 0
    assert all(isinstance(v, int) for v in record["equal"] + record["up"])
    dual = iter(arb(v) / scale for v in record["equal"])
    zside, zspectator, projection_price = [arb(v) / scale for v in record["up"]]
    assert min(zside, zspectator, projection_price) >= 0
    assert record["mode"] == "total" and record["conditional"]
    assert record["panels"] == PANELS and Fraction(record["rate"]) == RATE
    if record["probe_lo"] is not None:
        assert record["probe_hi"] is None
        orientation = 1
        edge = Fraction(str(record["probe_lo"]))
    else:
        orientation = -1
        edge = -Fraction(str(record["probe_hi"]))
    assert edge == Fraction(3, 50)
    levels = GRID + 1
    state = [arb(j) / GRID for j in range(levels)]
    side = features([(1 - x) / 2 for x in state])
    spectator = features(state)
    normal = [next(dual) for _ in range(PANELS)]
    pairs = [(a, b) for a in range(PANELS) for b in range(a + 1, PANELS)]
    row, col = {}, {}
    for pair in pairs:
        row[pair] = [next(dual) for _ in state]
        col[pair] = [next(dual) for _ in state]
    conditional = [[next(dual) for _ in state] for _ in normal]
    assert next(dual, None) is None

    side_weight = 2 + zside
    spectator_weight = 1 + zspectator

    def pair_value(a, b, j, k):
        return sum(kernel[a, b] * (
            side_weight * side[m][j] * side[m][k]
            + spectator_weight * spectator[m][j] * spectator[m][k]
        ) for m, kernel in enumerate(kernels))

    floor = arb(1) / 9 + enclose(Fraction(".16563")) - arb(1) / 1000
    residual = arb(0)
    for a in range(PANELS):
        slack_group = []
        for j, s in enumerate(state):
            dual_cost = normal[a] + conditional[a][j] * (s / PANELS - arb(1) / 3)
            dual_cost -= sum(col[b, a][j] for b in range(a))
            dual_cost -= sum(row[a, b][j] for b in range(a + 1, PANELS))
            objective = pair_value(a, a, j, j)
            objective += projection_price * orientation * probes[a] * (s - arb(1) / 3)
            slack_group.append((objective - dual_cost).upper())
        residual += max(arb(0), *slack_group)
    for a, b in pairs:
        slack_group = []
        for j, s in enumerate(state):
            for k, t in enumerate(state):
                dual_cost = row[a, b][j] + col[a, b][k]
                dual_cost += (conditional[a][j] * t + conditional[b][k] * s) / PANELS
                slack_group.append((2 * pair_value(a, b, j, k) - dual_cost).upper())
        residual += max(arb(0), *slack_group)
    upper = sum(normal) - (zside + zspectator) * (floor - tail)
    upper -= projection_price * enclose(edge)
    upper += residual + tail
    return orientation, upper, residual


def continuous_certificate(record, kernels, tail, probes, rate):
    """Bound a single label with arbitrary step widths, using a local mesh."""
    scale = record["scale"]
    assert isinstance(scale, int) and scale > 0
    assert all(isinstance(v, int) for v in record["equal"] + record["up"])
    assert record["mode"] == "spectator" and record["panels"] == PANELS
    assert Fraction(record["rate"]) == RATE
    assert Fraction(str(record["probe_lo"])) == Fraction(1, 10)
    assert record["probe_hi"] is None
    grid = [Fraction(x) for x in record["grid"]]
    assert grid[0] == 0 and grid[-1] == 1
    assert all(a < b for a, b in zip(grid, grid[1:]))
    state = [enclose(x) for x in grid]
    levels = len(state)
    angles = features(state)
    eq = iter(arb(v) / scale for v in record["equal"])
    up = iter(arb(v) / scale for v in record["up"])
    normal = [next(eq) for _ in range(PANELS)]
    pairs = [(a, b) for a in range(PANELS) for b in range(a + 1, PANELS)]
    row, col = {}, {}
    for pair in pairs:
        row[pair] = [next(eq) for _ in state]
        col[pair] = [next(eq) for _ in state]
    at_node, balance, projection, variance_price = [], [], [], []
    for _ in normal:
        equalities = [(next(eq), next(eq)) for _ in state]
        at_node.append([x for x, _ in equalities])
        balance.append([y for _, y in equalities])
        projection.append([next(up) for _ in state])
        variance_price.append(next(up))
    assert next(eq, None) is None and next(up, None) is None
    assert all(v >= 0 for row0 in projection for v in row0)
    assert all(v >= 0 for v in variance_price)

    def cost(a, b, j, k):
        return sum(kernel[a, b] * angles[m][j] * angles[m][k]
                   for m, kernel in enumerate(kernels))

    def priced_width(a, j):
        return balance[a][j] / PANELS - projection[a][j] * probes[a]

    d = 1 - rate**2
    constant = sum(normal) + sum(variance_price) / 4
    residual = arb(0)
    for a in range(PANELS):
        correction = []
        same_panel = []
        lo = enclose(Fraction(PANELS - a, PANELS))
        hi = enclose(Fraction(PANELS - a - 1, PANELS))
        x = (-lo.log()).sqrt()
        y = (-hi.log()).sqrt() if a < PANELS - 1 else None
        radial_moment = moments(arb(1), x, y, 2)[2]
        row_bound = d * ((lo.log() / d).exp() - ((hi.log() / d).exp() if y is not None else 0))
        row_bound += 2 * arb.pi().sqrt() * rate * radial_moment / d.sqrt()
        for j, s in enumerate(state):
            dual_cost = normal[a] - at_node[a][j] - balance[a][j] / 3
            dual_cost += projection[a][j] * (sum(probes) / 3 + arb(1) / 10)
            dual_cost -= sum(col[b, a][j] for b in range(a))
            dual_cost -= sum(row[a, b][j] for b in range(a + 1, PANELS))
            correction.append((-dual_cost).upper())
            same_panel.append((cost(a, a, j, j) - at_node[a][j] - priced_width(a, j) * s).upper())
            if j < levels - 1:
                t = state[j + 1]
                upper = 2 * cost(a, a, j, j + 1) + row_bound * (t - s)**2 / 2
                upper -= at_node[a][j] + at_node[a][j + 1] + variance_price[a]
                upper -= priced_width(a, j) * t + priced_width(a, j + 1) * s
                # Off-diagonal self-pairs have weight two in the group mass.
                same_panel.append((upper / 2).upper())
        residual += max(arb(0), *correction) + max(arb(0), *same_panel)
    for a, b in pairs:
        slack_group = []
        for j, s in enumerate(state):
            for k, t in enumerate(state):
                dual_cost = row[a, b][j] + col[a, b][k]
                dual_cost += (balance[a][j] * t + balance[b][k] * s) / PANELS
                dual_cost -= projection[a][j] * probes[b] * t + projection[b][k] * probes[a] * s
                slack_group.append((2 * cost(a, b, j, k) - dual_cost).upper())
        residual += max(arb(0), *slack_group)
    return constant + residual + tail, residual


def verify():
    ctx.prec = 256
    label_energy_at_nineteen_twentieths()
    rate = enclose(RATE)
    kernels, tail = radial_tables(rate)
    probe = spectral_probe()
    records = json.loads(INPUT.read_text())
    assert len(records) == 2
    signs = []
    robust_width = enclose(Fraction(1, 1250))
    drift = enclose(Fraction(1, 100000))
    denominator = 1 - rate - drift
    assert robust_width + (arb(8) / 9) * drift / denominator < arb(1) / 1000
    assert robust_width < arb(1) / (PANELS * GRID)
    for record in records:
        sign, bound, correction = certificate(record, kernels, tail, probe)
        signs.append(sign)
        gap = simplex(rate) - bound - 3 * robust_width - (arb(2) / 3) * drift / denominator
        assert gap > enclose(Fraction(6, 10000)), (sign, bound, correction, gap)
        print("probe sign", sign, "total stability upper", float(bound.upper()),
              "dual correction", float(correction.upper()), "robust gap", float(gap.lower()),
              flush=True)
    assert sorted(signs) == [-1, 1]
    pressure = json.loads(CONTINUOUS.read_text())
    bound, correction = continuous_certificate(pressure, kernels, tail, probe, rate)
    gap = arb(1) / 9 + enclose(Fraction(".16563")) - bound
    gap -= arb(1) / 6000 + (arb(8) / 9) * drift / denominator
    assert gap > enclose(Fraction(".00008")), (bound, correction, gap)
    print("continuous spectator upper", float(bound.upper()),
          "dual correction", float(correction.upper()), "robust floor gap", float(gap.lower()),
          flush=True)


if __name__ == "__main__":
    verify()
