"""Directed cyclic width comparison throughout [.892, .995]."""

import json
from fractions import Fraction as Q
from itertools import combinations
from math import lcm
from pathlib import Path

from flint import arb, ctx

from check_three_cell_d900_antipodal_energy_0920 import radial_energy
from check_three_cell_d900_transport_winner_tube_0920 import profile, real
from check_three_cell_radial_purity_extension import simplex

ROOT = Path(__file__).parent
PACKET = ROOT / "three_cell_d900_transport_winner_tube_0920.json"
K = (4, 5, 6, 7, 9)
LOW, HIGH = Q(223, 250), Q(199, 200)
RADIUS = Q(49, 2000)
HEAD_RADIUS = Q(1, 50)
RADIAL_NORM_LOSS = Q(1, 250)
ANGULAR_CAP_INCREASE = Q(1, 100)
CYCLIC_RETAINED = Q(4, 5)
N = 1030
HEAD_SCHEDULE = ((Q(23, 25), 20), (Q(19, 20), 48), (Q(49, 50), 64), (HIGH, 128))


def lattice_squared(profile, order):
    fractions = [order*value - (order*value).__floor__() for value in profile]
    n_up = sum(fractions)
    assert n_up in (0, 1, 2)
    order_by_fraction = sorted(range(3), key=fractions.__getitem__, reverse=True)
    for i in order_by_fraction[:int(n_up)]:
        fractions[i] -= 1
    return sum(value**2 for value in fractions)/order**2


def coefficients(r):
    tau = r**3
    head = [tau - r**k for k in K[:-1]]
    ninth_cap = tau - r**K[-1]
    total_cap = tau - sum(head)
    cap = arb(min(ninth_cap.lower(), total_cap.lower())).union(
        arb(min(ninth_cap.upper(), total_cap.upper()))
    )
    weights = (*head, real(Q(3, 4))*cap)
    assert 0 < weights[-1] < ninth_cap
    for size in range(2, len(K)+1):
        for subset in combinations(range(len(K)), size):
            degree = lcm(*(K[i] for i in subset))
            slack = tau - r**degree - sum(weights[i] for i in subset)
            assert slack > 0, (r, subset, slack)
    return weights


def reference_data(rows):
    edges = [Q(1), *(edge for edge, _, _ in rows)]
    widths = [width for _, width, _ in rows]
    masses = [real(a-b) for a, b in zip(edges[:-1], edges[1:], strict=True)]
    radial_norm, radial_coefficients = radial_energy(rows)
    radial_weights = [sum(z*z for z in vector) for vector in radial_coefficients]
    tail = radial_norm - sum(radial_weights)
    assert tail > 0

    # Integrals of 1, sqrt(t), t, t^(3/2), and t^2 over the radial panels.
    starts = [-real(edge).log() for edge in edges[:-1]]
    moments = {}
    for shape in (Q(3, 2), Q(2), Q(5, 2), Q(3)):
        raw = [t.gamma_upper(real(shape)) for t in starts] + [arb(0)]
        moments[shape-1] = [
            a-b for a, b in zip(raw[:-1], raw[1:], strict=True)
        ]
    sine = [[(arb.pi()*real(v)).sin()/arb.pi() for v in p] for p in widths]
    cosine = [[(arb.pi()*real(v)).cos() for v in p] for p in widths]
    first, second = [
        [sum(z*p[i] for z, p in zip(moments[power], sine, strict=True))
         for i in range(3)]
        for power in (Q(1, 2), Q(1))
    ]
    cap_norms = (2*sum(v*v for v in first), sum(v*v for v in second))

    # Inner products between the two derivative fields in the angular caps.
    derivative_gram = [
        sum(mass*sum(v*w*c*c for v, w, c in zip(left, right, row, strict=True))
            for mass, row in zip(moments[power], cosine, strict=True))
        for power, left, right in (
            (Q(1), first, first), (Q(3, 2), first, second), (Q(2), second, second)
        )
    ]

    squared_distances = [[real(lattice_squared(p, k)) for p in widths] for k in K]
    distances = [[value.sqrt() for value in row] for row in squared_distances]
    cycle = [
        sum(mass*value for mass, value in zip(masses, row, strict=True))
        for row in squared_distances
    ]
    cycle_gram = [
        [sum(mass*u*v for mass, u, v in zip(masses, left, right, strict=True))
         for right in distances]
        for left in distances
    ]
    return radial_norm, radial_weights, tail, cap_norms, derivative_gram, cycle, cycle_gram


def upper(r, data):
    radial_norm, radial_weights, tail, cap_norms, derivative_gram, cycle, cycle_gram = data
    first_cap, second_cap = cap_norms
    b11, b12, b22 = derivative_gram
    tau = r**3
    a, b = r-tau, r**2-tau
    weights = coefficients(r)
    eigenvalues = [r**(2*m) for m in range(1, len(radial_weights)+1)]
    radial = radial_weights[0] + eigenvalues[-1]*tail
    radial += sum(q*v for q, v in zip(eigenvalues[:-1], radial_weights[1:], strict=True))

    radial_gradient = sum(
        (q-tau)**2*v for q, v in zip(eigenvalues[:-1], radial_weights[1:], strict=True)
    ) + tau**2*tail
    angular_gradient = (16*a*a*b11 + 16*a*b*b12 + 4*b*b*b22).sqrt()
    cyclic_gradient = sum(
        x*y*cycle_gram[i][j]
        for i, x in enumerate(weights) for j, y in enumerate(weights)
    ).sqrt()
    cyclic_payment = sum(x*y for x, y in zip(weights, cycle, strict=True))

    radius = real(RADIUS)
    uncoupled = radial + tau*(1-radial_norm) + a*first_cap + b*second_cap - simplex(r)
    uncoupled += (2*radial_gradient.sqrt() + angular_gradient)*radius
    uncoupled += (2*a+3*b)*radius**2
    width_upper = uncoupled - cyclic_payment + 2*cyclic_gradient*radius

    return width_upper, uncoupled


def finite_predicate_upper(r, data, order):
    radial_norm, radial_weights, _, cap_norms, _, cycle, _ = data
    first_cap, second_cap = cap_norms
    measured = radial_weights[:order+1]
    unseen_mass = radial_norm - sum(measured)
    assert unseen_mass > 0
    tail_cap = r**(2*order+2)
    eigenvalues = [r**(2*m) for m in range(1, order+1)]
    radial = measured[0] + tail_cap*unseen_mass
    radial += sum(q*v for q, v in zip(eigenvalues, measured[1:], strict=True))
    measured_gradient = sum(
        (q-tail_cap)**2*v for q, v in zip(eigenvalues, measured[1:], strict=True)
    ).sqrt()
    tau = r**3
    a, b = r-tau, r**2-tau
    cyclic_payment = sum(x*y for x, y in zip(coefficients(r), cycle, strict=True))
    head_radius = real(HEAD_RADIUS)
    bound = radial + tau*(1-radial_norm) + a*first_cap + b*second_cap - simplex(r)
    bound += 2*measured_gradient*head_radius + (r**2-tail_cap)*head_radius**2
    bound += (tau-tail_cap)*real(RADIAL_NORM_LOSS)
    bound += (a+b)*real(ANGULAR_CAP_INCREASE) - real(CYCLIC_RETAINED)*cyclic_payment
    return bound

def main():
    ctx.prec = 640
    rows = profile(json.loads(PACKET.read_text())["outside_reference"])
    data = reference_data(rows)
    D, _, tail, angular, _, _, _ = data
    print("Radial norm, tail and angular caps", float(D.mid()),
          float(tail.mid()), [float(x.mid()) for x in angular], flush=True)

    # Attainment by the finite rational construction in the proof.
    assert real(Q(19, 100))*(1-D-real(Q(1, 2**128))) > real(Q(7, 25))**2

    worst = (float("-inf"), LOW, LOW)
    weak_worst = {order: worst for _, order in HEAD_SCHEDULE}
    for j in range(N):
        a, b = [LOW + (HIGH - LOW)*Q(k, N) for k in (j, j+1)]
        rates = real(a).union(real(b))
        bound, _ = upper(rates, data)
        assert bound < real(Q(-57, 100000)), (a, b, bound)
        worst = max(worst, (float(bound.upper()), a, b))

        order = next(order for endpoint, order in HEAD_SCHEDULE if b <= endpoint)
        weak_bound = finite_predicate_upper(rates, data, order)
        assert weak_bound < real(Q(-1, 10000)), (a, b, weak_bound)
        weak_worst[order] = max(weak_worst[order], (float(weak_bound.upper()), a, b))

    _, uncoupled = upper(real(Q(47, 50)), data)
    assert uncoupled > real(Q(1, 2000))
    print("Verified width radius", RADIUS, "rates", LOW, HIGH, "slabs", N)
    print("Worst upper", worst, "unadjusted upper at .94", uncoupled)
    print("Finite-predicate worst upper by retained degree",
          {2*order: value for order, value in weak_worst.items()})


if __name__ == "__main__":
    main()
