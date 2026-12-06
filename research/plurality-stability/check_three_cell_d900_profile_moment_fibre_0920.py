"""Directed replay of the width-dependent labelled angular bound."""
from fractions import Fraction
from itertools import product
import json
import lzma
from pathlib import Path

from flint import arb, arb_poly, ctx

from check_three_cell_d900_labelled_dual_0920 import HEAD, Proof, Q, scalar_descriptors
from check_three_cell_d900_tilted_trace_0920 import ETA, GAIN_GATE, H0, LAMBDA
from check_three_cell_d900_width_hulls_0920 import physical
from three_cell_d900_labelled_radial import (
    basis,
    directed_radial_data,
    dot,
    moments,
    physical_probes,
    width_intervals,
)


R0 = Fraction(23, 25)
LOW = Fraction(".892")
HIGH = Fraction(".92006")
CURVATURE = Fraction(".052")
PROFILE_BUDGET = Fraction(".00115")


def gauss_polynomial(poly, a, b):
    return dot(poly.coeffs(), moments(a, b, poly.degree()))


def reciprocal_curvature_integral(h, polynomial, weights, a, b, depth=0):
    """Bound the integral of a squared-probe sum divided by the common g."""
    midpoint = (a + b) / 2
    radius = (b - a) / 2
    lower = upper = arb(0)
    for weight, probe in zip(weights, h, strict=True):
        centered = probe(arb_poly([midpoint, 1])).coeffs()
        error = sum((abs(v) * radius**k for k, v in enumerate(centered[1:], 1)), arb(0)).upper()
        center = abs(centered[0])
        lower += weight * (center - error).max(0)
        upper += weight * (center + error)
    if lower > 0 and upper < Q("3/2") * lower:
        return (gauss_polynomial(polynomial, a, b) / lower).upper()
    assert depth < 26 and a < midpoint < b
    return (
        reciprocal_curvature_integral(h, polynomial, weights, a, midpoint, depth + 1)
        + reciprocal_curvature_integral(h, polynomial, weights, midpoint, b, depth + 1)
    )


def radial_absorption(packet, profile, radial, projection):
    """Verify the weighted residual norm for the three exact radial probes."""
    descriptors = list(scalar_descriptors())
    active = []
    for row_index, encoded in packet["scalar"]:
        row = descriptors[row_index]
        if row[0] == "res_mass":
            j = row[1]
            weight = Q(Fraction(encoded, packet["scale"])) * radial["residual_variance_caps"][j].sqrt()
            assert weight > 0
            active.append((j, weight))
    probes = physical_probes()
    _, states, _, _ = basis(packet["project"], packet["normalize"])
    radial_probes = [(m, a) for (m, ell), a in zip(HEAD, probes, strict=True) if ell == 0]
    panels = []
    for state, remainder, _ in states:
        coefficients = state.tolist()
        base = remainder.tolist()
        h = [
            arb_poly([dot(probes[j][1:], column) for column in zip(*base, strict=True)])
            for j, _ in active
        ]
        errors = []
        for projected, (m, probe) in zip(projection, radial_probes, strict=True):
            alpha = ((8 - m) * Q(R0)**m).sqrt()
            errors.append(arb_poly([
                alpha * a - dot(projected, col)
                for a, col in zip(probe, zip(*coefficients, strict=True), strict=True)
            ]))
        panels.append((h, sum((e * e for e in errors), arb_poly([0]))))

    trace = arb(0)
    for left, right, panel, widths in width_intervals(profile):
        h, energy = panels[panel]
        spread = (1 - dot(widths, widths)).sqrt()
        assert spread > 0
        weights = [w / spread for _, w in active]
        if right is None:
            edge = arb(8)
            assert left < edge
            trace += reciprocal_curvature_integral(h, energy, weights, left, edge)
            # h_0(x) has unit slope on the last Bernstein panel.
            constant, slope = h[0].coeffs()
            assert active[0][0] == 0 and slope == 1 and edge + constant > 0
            trace += (gauss_polynomial(energy, edge, None) / (weights[0] * (edge + constant))).upper()
        else:
            trace += reciprocal_curvature_integral(h, energy, weights, left, right)
    assert trace < Q(CURVATURE), trace
    print("Conditional radial-probe absorption trace upper", trace.upper(), flush=True)


def state_cost(packet):
    """A Lipschitz bound in the maximum entry change of the state table."""
    total = Fraction(0)
    scale = packet["scale"]
    descriptors = list(scalar_descriptors())
    for row_index, multiplier in packet["scalar"]:
        row = descriptors[row_index]
        kind = row[0]
        if kind == "pair":
            cost = 2
        elif kind in ("circle", "alias"):
            cost = Fraction(1, 2)
        elif kind == "grid":
            cost = 4 * sum(row[3])
        else:
            continue
        total += cost * Fraction(multiplier, scale)
    total += 9 * sum(Fraction(z, scale) for _, z in packet["label"])
    for (name, _), z in packet["structural"]:
        total += (6 if name == "tri" else 12) * Fraction(z, scale)
    # The eight Fourier positivity blocks are followed by the fourteen
    # local two-by-two covariance blocks.
    for factor in packet["cone"][8:22]:
        total += 5 * sum(Fraction(z, scale)**2 for row in factor for z in row)
    assert total < 90
    print("Lipschitz constant for the labelled state table", float(total), flush=True)
    return total


def simplex_signed_head(r):
    a, b = (-r).acos(), (r / 2).acos()
    d, e = 1 - r*r, 1 - r*r/4
    scale = 3 / (4 * arb.pi()**2)
    first = scale * (2*a/d.sqrt() + b/e.sqrt())
    second = scale * (2/d + 2*a*r/(d*d.sqrt()) - 1/(2*e) + b*r/(4*e*e.sqrt()))
    head = 8*scale*(a*a-b*b) - r*first
    return head, 7*first-r*second


def rate_band(upper):
    """Use the first and seventh powers to compare the positive head."""
    edges = [LOW + Fraction(k, 10000) for k in range(281)]
    assert edges[-1] == R0
    for a, b in zip(edges, edges[1:]):
        r = Q(a).union(Q(b))
        slope = simplex_signed_head(r)[1]
        assert slope < upper/Q(R0)
    edge = Q(R0)
    head = simplex_signed_head(edge)[0]
    assert simplex_signed_head(edge.union(Q(HIGH)))[1] > 0
    margin = head - upper*(Q(HIGH)/edge)**7
    assert margin > Q(".0004")
    print("Right-contact margin on [.892,.92006]", margin.lower(), flush=True)


def separated_oscillations(profile):
    """Exact moments witnessing separation from the previous width regions."""
    variance = lower_weighted_variance = Fraction(0)
    rows = []
    for a, b, p, q in profile:
        assert p == q
        a, b = Fraction(a), Fraction(b)
        row = tuple(map(Fraction, p))
        rows.append((a, b, row, row))
        local = 1 - sum(x*x for x in row)
        variance += (b-a)*local
        if a < Fraction(1, 2):
            lower_weighted_variance += (min(b, Fraction(1, 2))-a)*local
    # t=-log(y), so sqrt(2t) >= 1 in the tail y <= 1/2.
    assert 2*arb(2).log() > 1
    assert variance/16 > Fraction(".033")
    assert lower_weighted_variance/16 > Fraction(".015")
    print("Squared separation from all previous width hulls",
          float(variance/16), "weighted lower", float(lower_weighted_variance/16), flush=True)
    # The oscillations preserve both physical probes and use extra radial trace.
    x1, z1, x2, z2 = physical(rows)
    head = (x1, x1 + z1, x2, x2 + z2)
    trace = Fraction(2, 3) - variance + variance/16
    gate = Q(LAMBDA * (trace - GAIN_GATE))
    gate += sum(Q(a) * (x - Q(y)) for a, x, y in zip(ETA, head, H0, strict=True))
    assert gate > Q(".268")
    print("Tilted trace gate on the oscillatory family at s=1/4", gate.lower(), flush=True)


def main():
    ctx.prec = 270
    directory = Path(__file__).resolve().parent
    dual = json.loads(lzma.decompress((directory/"three_cell_d900_labelled_dual_0920.json.xz").read_bytes()))
    profile = json.loads((directory/"three_cell_d900_width_hulls_0920.json").read_text())["anchors"]["fit208"]
    data = json.loads((directory/"three_cell_d900_profile_projection_0920.json").read_text())
    rational_projection = [[Fraction(x) for x in row] for row in data]
    assert len(rational_projection) == 3 and all(len(row) == 14 for row in rational_projection)
    frobenius_squared = sum(z*z for row in rational_projection for z in row)
    assert frobenius_squared < Fraction(".55")
    projection = [[Q(z) for z in row] for row in rational_projection]
    radial = directed_radial_data(dual, profile)
    reference = Proof(dual, radial).prove()
    assert all(radial["covariance"][k][k] > 0 for k in range(42))
    radial_absorption(dual, profile, radial, projection)
    lipschitz = state_cost(dual)
    for state_error, score_limit in [("1e-6", ".001"), ("1e-5", ".00024")]:
        epsilon = Fraction(state_error)
        projected_cost = 42 * epsilon**2 * frobenius_squared / (1 - CURVATURE)
        assert lipschitz * epsilon + projected_cost + Fraction(score_limit) < PROFILE_BUDGET
    upper = reference + Q(PROFILE_BUDGET)
    assert upper < Q("2.76947"), upper
    print("Width moment region positive head upper at .920", upper.upper(), flush=True)
    rate_band(Q("2.76947"))
    separated_oscillations(profile)


if __name__ == "__main__":
    main()
