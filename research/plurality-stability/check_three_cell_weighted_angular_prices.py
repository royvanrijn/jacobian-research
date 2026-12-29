"""Replay the two amplitude cones with the existing polar and chord bounds."""

import json
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q

from flint import arb, ctx

from check_three_cell_boundary_angular_fixed_bands import (
    curvature_bound, enclose, noise, rate_excess,
)
from check_three_cell_compatible_polar import polar_head, validate_profile
from check_three_cell_equal_pair_aligned import (
    INPUT, REFINED_INPUT, shared_first_mode_loss,
)


def check_cone(path):
    ctx.prec = 120
    data = json.loads(path.read_text())
    survival = tuple(map(Q, data["survival"]))
    x = tuple(map(Q, data["single_label_mass"]))
    widths = tuple((a, (1-a)/2, (1-a)/2) for a in x)
    validate_profile(survival, widths)
    assert max(x) <= Q(".342")
    amplitude = 2 * (max(x) - Q(1, 3))
    assert amplitude > 0
    order = data["order"]
    # Reuse the rate grid, bisecting only the last three intervals.
    nodes = [Q(".95") + j*Q(1, 800) for j in range(14)]
    nodes += [Q(".96625") + j*Q(1, 1600) for j in range(1, 7)]
    assert nodes[-1] == Q(".97")
    jobs = [(r, order, survival, widths) for r in nodes]
    with ProcessPoolExecutor(max_workers=4) as pool:
        excess = {r: arb(y) for r, y in pool.map(rate_excess, jobs)}
    lower = arb(1)
    for l, v in zip(nodes, nodes[1:]):
        r = enclose(v)
        margin, loss = shared_first_mode_loss(
            r, survival, x, scale=(1-r*r)/(1+2*r/3))
        assert margin > arb(".9")
        loss *= enclose(Q(3, 4)*l/v*((1-v*v)/(1-l*l))**2)
        error = enclose((1-l*l)*amplitude**3/5)
        ul, uv = noise(l), noise(v)
        curvature = curvature_bound(l, v, survival, x)
        chord = min((ul*(loss-error-excess[l])).lower(),
                    (uv*(loss-error-excess[v])).lower())
        bound = ((chord-curvature*(ul-uv)**2/8)/ul).lower()
        assert bound > arb("1e-7"), (path.name, l, v, bound)
        lower = min(lower, bound)
    print(path.name, "uniform deficit / amplitude squared >", lower, flush=True)
    if path == REFINED_INPUT:
        for r, lo, hi in [(".9613", "1.54e-8", "1.55e-8"),
                          (".97", "1.78e-6", "1.80e-6")]:
            gain = polar_head(enclose(Q(r)), order, survival, widths)[0]
            assert arb(lo) < gain < arb(hi)
            print("aligned gain", r, gain, flush=True)
        r = enclose(Q(".9613"))
        margin, loss = shared_first_mode_loss(
            r, survival, x, scale=(1-r*r)/(1+2*r/3))
        assert margin > arb(".9")
        assert loss > arb("3.16e-6")
        assert enclose((1-Q(".9613")**2)*amplitude**3/5) < arb("3e-8")


if __name__ == "__main__":
    check_cone(REFINED_INPUT)
    check_cone(INPUT)
