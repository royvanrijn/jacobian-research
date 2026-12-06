"""Replay the exact shared widths in a western AS9 diagnostic."""
from fractions import Fraction as Q
import json
from pathlib import Path

from flint import arb, ctx

from check_three_cell_d900_joint_moment_0920 import directions
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_radial_residual_price import laguerre_values

INPUT = Path(__file__).with_name("three_cell_as9_western_residual_profile_0920.json")


def main():
    ctx.prec = 100
    data = json.loads(INPUT.read_text())
    rate = Q(data["rate"])
    assert rate == Q(".920")
    edges = tuple(map(Q, data["survival_edges"]))
    widths = tuple(tuple(map(Q, row)) for row in data["widths"])
    assert len(edges) == len(widths) + 1 and edges[0] == 1 and edges[-1] == 0
    assert all(len(p) == 3 and min(p) >= 0 and sum(p) == 1 for p in widths)
    masses = tuple(a - b for a, b in zip(edges[:-1], edges[1:], strict=True))
    assert all(m > 0 for m in masses)
    assert all(sum(m * p[i] for m, p in zip(masses, widths, strict=True)) == Q(1, 3)
               for i in range(3))

    caps = tuple(max(row[i] for row in widths) for i in range(3))
    assert caps[1] < Q(".51") and caps[2] < Q(".51")
    # Zeroth moment matching makes each alternating tag occupy M/2.
    # A Markov radial row gives K_min M <= 1 on every selected shell.
    impurity_cost_over_mass = 2 * (1 - Q(".51"))
    covariance_gain_over_mass = (enclose(rate).asin() / arb.pi()).upper()
    assert enclose(impurity_cost_over_mass) - covariance_gain_over_mass > enclose(Q(".60"))

    degree = len(directions()[0])
    primitive = []
    for edge in edges[:-1]:
        e = enclose(edge)
        L = laguerre_values(-e.log(), degree)
        primitive.append(tuple(e * (L[n - 1] - L[n]) for n in range(1, degree + 1)))
    primitive.append((arb(0),) * degree)
    spectral = tuple(
        tuple(sum((post[n] - pre[n]) * enclose(p[i])
                  for pre, post, p in zip(primitive[:-1], primitive[1:], widths, strict=True))
              for n in range(degree))
        for i in range(3)
    )
    common = tuple(
        tuple(sum(enclose(c) * s for c, s in zip(probe, m, strict=True)) for m in spectral)
        for probe in directions()
    )
    head = (common[0][0], -common[0][2], common[1][0], -common[1][2])
    expected = ((".12515", ".12517"), (".06750", ".06752"),
                (".04468", ".04470"), (".02472", ".02474"))
    assert all(enclose(Q(a)) < v < enclose(Q(b))
               for v, (a, b) in zip(head, expected, strict=True))
    print("Exact balanced panels", len(widths), "label width caps", tuple(map(float, caps)))
    print("Physical D900 heads", [v.str(10) for v in head])
    print("Every AS9 lower-gain expression divided by selected mass is less than -.60")


if __name__ == "__main__":
    main()
