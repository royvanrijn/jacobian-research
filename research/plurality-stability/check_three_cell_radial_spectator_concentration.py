"""Directed scalar radial exclusion by resolvent concentration comparison."""
from fractions import Fraction as Q
import math

from flint import arb, ctx

from check_three_cell_d900_binary_cap import simplex
from check_three_cell_d900_binary_annulus_wider_band import curvature
from check_three_cell_radial_angular_prices import enclose


GRID = 9216
STEPS = 6
RATES = tuple(map(Q, (".892", ".906", ".920", ".930", ".940", ".950", ".960", ".970", ".975")))
EARLY_IMPURITY = Q(7, 2000)
LATE_IMPURITY = Q(1, 500)
RESERVE = Q(1, 2500)


def interpolant(values):
    """Dyadics proposed by the floating-point linear solve."""
    slopes = [values[1] - values[0]]
    slopes.extend((v - u)/2 for u, v in zip(values, values[2:]))
    slopes.append(values[-1] - values[-2])
    # Round the shared nodal slopes and values before constructing the cubics.
    nodes = [arb(round(v*2**48))/2**48 for v in values]
    slopes = [arb(round(v*2**48))/2**48 for v in slopes]
    for i, (left, right) in enumerate(zip(nodes, nodes[1:])):
        gap = right-left
        a, b = slopes[i:i+2]
        yield left, a, 3*gap-2*a-b, -2*gap+a+b


def coefficient(mass):
    v = min(mass, 1-mass)
    return -enclose(v)**2*enclose(v).log() if v else arb(0)


def resolvent_inverse(diagonal, rhs):
    """Fast tridiagonal proposal. The output is checked between the nodes."""
    c = [0.]
    b = [0.]
    for q, x in zip(diagonal, rhs[1:-1], strict=True):
        inv = 1/(1+2*q-q*c[-1])
        c.append(q*inv)
        b.append((x+q*b[-1])*inv)
    values = [0.]*(len(rhs))
    for j in range(len(rhs)-2, 0, -1):
        values[j] = b[j]+c[j]*values[j+1]
    return values


def residual_lower(poly, rhs, q0, q1, qmid):
    """Bernstein range of the midpoint residual and signed diffusion error."""
    a, b, c, d = (x-y for x, y in zip(poly, rhs, strict=True))
    u, v = 2*poly[2], 6*poly[3]
    a -= qmid*u
    b -= qmid*v
    bernstein = (a, a+b/3, a+2*b/3+c/3, a+b+c+d)
    deviation = max(abs(q0-qmid).upper(), abs(q1-qmid).upper())
    return min(x.lower() for x in bernstein)-deviation*max(abs(u).upper(),abs(u+v).upper())


def radial_upper(rate, grid=GRID, steps=STEPS):
    assert grid > 0 and grid % 6 == 0 and steps > 0
    step = -2*enclose(rate).log()/steps
    q = [step*grid**2*coefficient(Q(i,grid)) for i in range(grid+1)]
    qmid = [step*grid**2*coefficient(Q(2*i+1,2*grid)) for i in range(grid)]
    initial = [min(Q(i,grid),Q(1,3))-Q(i,3*grid) for i in range(grid+1)]
    current = list(map(float, initial))
    previous = [(enclose(u), enclose(v-u), arb(0), arb(0))
                for u,v in zip(initial,initial[1:])]
    total_slack = arb(0)
    diagonal = [float(x.mid()) for x in q[1:-1]]
    for _ in range(steps):
        current = resolvent_inverse(diagonal,current)
        proposal = list(interpolant(current))
        lower = min(residual_lower(poly,rhs,l,r,m).lower()
                    for poly,rhs,l,r,m in zip(proposal,previous,q[:-1],q[1:],qmid,strict=True))
        total_slack += max(arb(0), -lower)
        previous = proposal
    assert total_slack < enclose(Q(1,8000)), total_slack
    return arb(1)/9+previous[grid//3][0]+total_slack, total_slack


def halfspace_upper(rate, pieces=8192):
    # The upper endpoint Riemann sum is valid after the substitution r = sin(u).
    a = enclose(Q(".43072729"))
    assert (a/arb(2).sqrt()).erf() < arb(1)/3
    d = enclose(rate).asin()/pieces
    return arb(1)/9+d*sum((-a**2/(1+(d*i).sin())).exp()
                         for i in range(1,pieces+1))/(2*arb.pi())


def main():
    ctx.prec = 100
    bounds = {}
    for rate in RATES:
        radial, slack = radial_upper(rate)
        gap = simplex(rate)-2*halfspace_upper(rate)-radial
        bounds[rate] = gap
        print(rate, "radial upper", radial.upper(), "residual debit", slack.upper(),
              "gap lower", gap.lower(), flush=True)
    for (lo, hi) in zip(RATES,RATES[1:]):
        impurity = EARLY_IMPURITY if hi <= Q(".950") else LATE_IMPURITY
        # Round the endpoint reserves downward before any chord calculation.
        endpoint = [Q(math.floor(float((bounds[r]-enclose(r*impurity)).lower())*10**6)-1,
                      10**6) for r in (lo,hi)]
        assert all(enclose(v)<bounds[r]-enclose(r*impurity) for r,v in zip((lo,hi),endpoint))
        A = simplex(lo)-enclose(endpoint[0])
        B = simplex(hi)-enclose(endpoint[1])
        cap = curvature(Q(".975"))
        pieces = 16
        error = enclose(cap*((hi-lo)/pieces)**2/8)
        margin = min((simplex((1-v)*lo+v*hi)-enclose(1-v)*A-enclose(v)*B).lower()
                     for v in (Q(j,pieces) for j in range(pieces+1)))-error
        print(lo, hi, "impurity", impurity, "uniform deficit lower", margin.lower(), flush=True)
        assert margin > enclose(RESERVE)


if __name__ == "__main__":
    main()
