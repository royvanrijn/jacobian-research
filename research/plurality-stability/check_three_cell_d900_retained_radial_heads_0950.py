"""Directed .950 radial compression retaining the two exact .920 probes."""
from fractions import Fraction as Q
import json
from pathlib import Path

from flint import arb_mat, ctx

from check_three_cell_d900_joint_moment_0920 import directions
from check_three_cell_radial_angular_prices import enclose, positive_pivots
from check_three_cell_sharp_angular_diagonal import sharp_gram, sharp_rows


PACKET = Path(__file__).with_name("three_cell_d900_retained_radial_heads_0950.json")
LEFT, RIGHT = Q(".892"), Q(".950")
DEGREE = 96
TAIL_CAP = Q(".001353")
COEFFICIENTS = (Q(".868"), Q(".768"))


def witness_moments(probes, values):
    """Moments of the exact equal-survival step witness."""
    n = len(values)
    assert n == 24 and sum(values) == 0
    assert all(type(a) is int and 3*abs(a) < 2**24 for a in values)
    largest = max(abs(a) for a in values)
    assert Q(largest,2**24) > Q(".28")
    values = tuple(Q(a,2**24) for a in values)
    primitives = []
    for j in range(n):
        survival = enclose(Q(n-j,n))
        t = -survival.log()
        laguerre = [enclose(Q(1)), 1-t]
        for k in range(1,DEGREE):
            laguerre.append(((2*k+1-t)*laguerre[k]-k*laguerre[k-1])/(k+1))
        primitives.append(tuple(survival*(a-b) for a,b in zip(laguerre,laguerre[1:])))
    primitives.append((enclose(Q(0)),)*DEGREE)
    lag_moments = tuple(sum(enclose(a)*(v[k]-u[k])
                            for a,u,v in zip(values,primitives,primitives[1:]))
                        for k in range(DEGREE))
    return tuple(sum(enclose(b*RIGHT**k)*v for k,(b,v) in enumerate(zip(row,lag_moments),1))
                 for row in probes)


def replay():
    ctx.prec = 1200
    gram, tail = sharp_gram(sharp_rows(LEFT, fine=True), RIGHT, DEGREE)
    assert tail < enclose(TAIL_CAP)
    inv = gram.inv()
    head = tuple(tuple(a/RIGHT**n for n, a in enumerate(probe, 1))
                 for probe in directions())
    head = tuple(probe+(Q(0),)*(DEGREE-len(probe)) for probe in head)
    identity = arb_mat([[int(i == j) for j in range(DEGREE)] for i in range(DEGREE)])
    cases = json.loads(PACKET.read_text())
    for rank, (case,c) in enumerate(zip(cases, COEFFICIENTS, strict=True), 3):
        assert (Q(case["left"]),Q(case["right"]),Q(case["c"]),case["degree"]) == (LEFT,RIGHT,c,DEGREE)
        scaled = case["extras"]
        assert len(scaled)==rank-2
        assert all(len(v)==DEGREE and all(type(a) is int for a in v) for v in scaled)
        probes = head + tuple(tuple(Q(v,2**24) for v in row) for row in scaled)
        basis = arb_mat([[enclose(x) for x in row] for row in zip(*probes,strict=True)])
        matrix = case["penalty"]
        assert len(matrix)==rank and all(len(row)==rank for row in matrix)
        assert all(type(a) is int and a==matrix[j][i]
                   for i,row in enumerate(matrix) for j,a in enumerate(row))
        theta = arb_mat([[enclose(Q(v,2**36)) for v in row] for row in matrix])
        pivot_theta = positive_pivots(theta)
        pivot_residual = positive_pivots(enclose(c-TAIL_CAP)*inv-identity+basis*theta*basis.transpose())
        print(LEFT, RIGHT, rank, "probes", c, "tail upper", float(tail.upper()),
              "penalty pivot", float(pivot_theta), "residual pivot", float(pivot_residual),
              flush=True)
        if rank == 4:
            probe_gram = basis.transpose()*gram*basis
            positive_pivots(probe_gram)
            diagonal = (Q(3), Q(3), Q(3), Q(-13,100))
            roof = arb_mat([[enclose(diagonal[i] if i == j else Q(0))
                             for j in range(rank)] for i in range(rank)])
            pivot_cone = positive_pivots(roof-theta+enclose(1-c)*probe_gram.inv())
            print("directional exclusion pivot", float(pivot_cone), flush=True)
            moment = witness_moments(probes,case["directional_witness"])
            assert all(abs(v) < enclose(Q(1,10**6)) for v in moment[:3])
            assert enclose(Q(".043")) < moment[3] < enclose(Q(".044"))
            print("exact witness scalar moments", [float(v) for v in moment], flush=True)


if __name__ == "__main__":
    replay()
