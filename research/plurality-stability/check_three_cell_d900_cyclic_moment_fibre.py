
"""Directed mean-preserving cyclic comparison on [.892,.995]."""

import json
from fractions import Fraction as Q

from flint import ctx

from check_three_cell_d900_cyclic_width_band import (
    HIGH, K, LOW, PACKET, coefficients, lattice_squared, profile, real, reference_data,
)
from check_three_cell_d900_tilted_trace_0920 import (
    ETA, GAIN_GATE, H0, LAMBDA, PACKET as TRACE_PACKET, step_profile,
)
from check_three_cell_d900_width_hulls_0920 import physical
from check_three_cell_radial_purity_extension import simplex


HEAD_SCHEDULE = (
    (Q(".920"), 24), (Q(".950"), 48), (Q(".980"), 64), (Q(".997"), 128),
)
STEP = Q(".0001")


def orbit_variance(widths, order):
    """Minimum squared variance of lattice counts with this categorical mean."""
    fractions = [order * p - (order * p).__floor__() for p in widths]
    return sum(u * (1 - u) for u in fractions) / order**2


def orbit_profile(rows):
    live = [Q(0) for _ in K]
    previous = Q(1)
    for edge, widths, _ in rows:
        for i, order in enumerate(K):
            live[i] += (previous - edge) * orbit_variance(widths, order)
        previous = edge
    assert min(live) > 0
    return tuple(map(real, live))


def bound(rate, data, orbit, order, errors):
    norm, all_weights, _, angular, _, _, _ = data
    measured = all_weights[:order + 1]
    unseen_mass = norm - sum(measured)
    assert unseen_mass > 0
    panel_error, angular_error, radial_error = errors
    # Keep one negative coefficient for all radial degrees beyond the head.
    tau = rate**3
    a = rate * (1 - rate**2)
    b = rate**2 * (1 - rate)
    tail = rate**(2 * order + 2)
    lambdas = coefficients(rate)
    complement = rate + rate**2 + rate**3 + rate**4 - 3
    extra_limit = real(Q(3, 4)) * (1 - rate**6)
    curvature = tau * (complement / 4).max(complement - extra_limit) - tail
    assert curvature > 0, (rate, curvature)
    eigen = [rate**(2*j) for j in range(1, order + 1)]
    excess = [
        eigenvalue * (1 - rate**(2 * (order + 1 - j)))
        for j, eigenvalue in enumerate(eigen, 1)
    ]
    radial = measured[0] + tail * unseen_mass
    radial += sum(u * w for u, w in zip(eigen, measured[1:], strict=True))
    cyclic = sum(x * y for x, y in zip(lambdas, orbit, strict=True))
    base = radial + tau * (1 - norm) + a * angular[0] + b * angular[1] - cyclic

    panel = real(panel_error) * (tau - tail + sum(x/k for x, k in zip(lambdas, K, strict=True)))
    radial_cost = 2 * real(radial_error) * sum(
        x*x*w for x, w in zip(excess, measured[1:], strict=True)
    ).sqrt()
    radial_cost += excess[0] * real(radial_error**2)
    angular_cost = real(angular_error) * (4*a*(angular[0]/2).sqrt() + 2*b*angular[1].sqrt())
    angular_cost += (2*a + b) * real(angular_error**2)
    return (base - simplex(rate) + panel + radial_cost + angular_cost), curvature



def check_region(name, rows, end, errors, deficit):
    data = reference_data(rows)
    orbit = orbit_profile(rows)
    worst = (float("-inf"), LOW)
    least = (float("inf"), LOW)
    steps = (end - LOW) / STEP
    assert steps.denominator == 1
    for i in range(int(steps)):
        left = LOW + i * STEP
        right = left + STEP
        rate = real(left).union(real(right))
        degree = next(n for endpoint, n in HEAD_SCHEDULE if right <= endpoint)
        gain, curvature = bound(rate, data, orbit, degree, errors)
        assert gain < -real(deficit), (name, left, right, gain)
        worst = max(worst, (float(gain.upper()), left))
        least = min(least, (float(curvature.lower()), left))
    print(name, "uniform gain upper", worst, "smallest retained curvature", least, flush=True)
    return data


def check_purified_example(name, rows, mixing):
    """Check attained widths outside the trace gate and its width ball."""
    variance = Q(0)
    old_ninth = new_ninth = Q(0)
    profile_rows = []
    previous = Q(1)
    for edge, widths, _ in rows:
        mass = previous - edge
        variance += mass * (1 - sum(x*x for x in widths))
        old_ninth += mass * lattice_squared(widths, 9)
        for assigned, weight in enumerate(widths):
            mix = tuple((1-mixing)*x + mixing*int(i == assigned) for i, x in enumerate(widths))
            new_ninth += mass * weight * lattice_squared(mix, 9)
        profile_rows.append((edge, previous, widths, widths))
        previous = edge
    trace = Q(2, 3) - (1-mixing**2)*variance
    x1, z1, x2, z2 = physical(profile_rows[::-1])
    head = (x1, x1+z1, x2, x2+z2)
    gate = real(LAMBDA * (trace - GAIN_GATE))
    gate += sum(real(w)*(x - real(y)) for w, x, y in zip(ETA, head, H0, strict=True))
    assert gate > 1, (name, gate)
    if name == "cyclic reference":
        assert new_ninth < Q(13, 20)*old_ninth
        assert real(mixing**2*variance) > real(Q(".190"))
    else:
        assert 2*mixing*variance > Q(".406")
        assert real(mixing**2*variance) > real(Q(".10"))
    print(name, "purified example gate lower", gate.lower(),
          "squared distance lower from preserved references", float(mixing**2*variance), flush=True)


def main():
    ctx.prec = 640
    q = profile(json.loads(PACKET.read_text())["outside_reference"])
    edges, widths = step_profile(TRACE_PACKET["high_trace"]["law"])
    q_high = [(edge, p, None) for edge, p in zip(edges[-2::-1], widths[::-1], strict=True)]
    checks = [
        ("cyclic reference", q, HIGH, (".001", ".002", ".025"), ".0012", Q(2, 3)),
        ("high trace", q_high, Q(".997"), (".005", ".005", ".045"), ".0035", Q(1, 2)),
    ]
    for name, rows, end, errors, margin, mixture in checks:
        check_region(name, rows, end, tuple(map(Q, errors)), Q(margin))
        check_purified_example(name, rows, mixture)


if __name__ == "__main__":
    main()
