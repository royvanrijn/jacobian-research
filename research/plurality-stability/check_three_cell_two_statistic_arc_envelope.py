"""Directed replay of the exact two-statistic aligned arc comparator."""

import json
from fractions import Fraction
from math import comb
from pathlib import Path

from flint import arb, arb_mat, ctx

from check_three_cell_aligned_pair_midpoint import cosine_weights
from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_phase_rate_transport import simplex
from check_three_cell_radial_angular_prices import enclose


FIXTURE = Path(__file__).with_name("three_cell_shifted_midpoint_trial.json")
RADIAL_HEAD = 720
ANGULAR_HEAD = 64
ORIENTATION_HEAD = 1240


def load_widths():
    data = json.loads(FIXTURE.read_text())
    scale = data["denominator"]
    widths = [tuple(Fraction(value, scale) for value in row)
              for row in data["widths"]]
    count = len(widths)
    assert count == data["panel_count"]
    assert all(min(p) >= 0 and sum(p) == 1 for p in widths)
    assert all(sum(column) == Fraction(count, 3) for column in zip(*widths))
    return widths


def midpoint(x, u):
    root = (2*u-arb(1)/3+2*x-3*x*x).nonnegative_part().sqrt()
    return x, (1-x-root)/2, (1-x+root)/2


def extremal_pair(p, q):
    """Enclose the universal maximizer at the two exact squared norms."""
    u_exact = sum(((a+b)/2-Fraction(1,3))**2 for a,b in zip(p,q))
    dist_exact = sum((a-b)**2 for a,b in zip(p,q))
    u, dist = enclose(u_exact), enclose(dist_exact)
    if u_exact >= Fraction(1,6):
        x = arb(0)
    else:
        # At minimum x the two large midpoint widths agree. Its maximum
        # D is 8(1/3+sqrt(U/6))^2. Compare D to this value exactly.
        difference = dist_exact/8 - Fraction(1,9) - u_exact/6
        if difference <= 0 or difference**2 <= 2*u_exact/27:
            x = arb(1)/3-(2*u/3).sqrt()
        else:
            x = (1-(1-dist+12*u).nonnegative_part().sqrt())/4
    m = midpoint(x,u)
    length = (dist/2).sqrt().min(2*m[1])
    small = ((2*dist-3*length**2).nonnegative_part().sqrt()-length)/2
    delta = (small, length, -small-length)
    return ([a+b/2 for a,b in zip(m,delta)],
            [a-b/2 for a,b in zip(m,delta)])


def gamma_panel_matrix(rate, count, head):
    scale = 1-rate**2
    survival = [[arb(1)]*(head+1)]
    for j in range(1,count):
        x = -(arb(count-j)/count).log()/scale
        survival.append([(-x).exp(),*gamma_survival(x,head)])
    survival.append([arb(0)]*(head+1))
    return arb_mat(head+1,count,[survival[j][n]-survival[j+1][n]
                                 for n in range(head+1) for j in range(count)])


def radial_weights(rate, head):
    d = 1-rate**2
    b = [d,d*rate*arb.pi()/2]
    for n in range(2,head+1):
        b.append(b[n-2]*rate**2*n/(n-1))
    return b


def weighted_angular(height, weights, doses, panel_count):
    columns = len(weights)
    gamma = arb_mat(columns,panel_count,[height[n,j]
                                        for n in range(columns) for j in range(panel_count)])
    weighted = arb_mat(columns,panel_count,[weights[n]*gamma[n,j]
                                            for n in range(columns) for j in range(panel_count)])
    kernel = gamma.transpose()*weighted
    return sum(kernel[i,j]*doses[i*panel_count+j]
               for i in range(panel_count) for j in range(panel_count))


def moments_for_pairs(pairs, frequency):
    return [sum((frequency*a).sin_pi()*(frequency*b).sin_pi() for a,b in zip(p,q))
            for p,q in pairs]


def certify(rational_rate, widths):
    rate = enclose(rational_rate)
    count = len(widths)
    lobes = [(p,q) for p in widths for q in widths]
    wrapped = [extremal_pair(p,q) for p,q in lobes]
    raw = [(list(map(enclose,p)),list(map(enclose,q))) for p,q in lobes]
    gamma = gamma_panel_matrix(rate,count,ORIENTATION_HEAD)
    weights = radial_weights(rate,ORIENTATION_HEAD)
    polar = [cosine_weights(n) for n in range(RADIAL_HEAD+1)]
    head = [[arb(0)]*(RADIAL_HEAD+1) for m in range(ANGULAR_HEAD+1)]
    arc_tail = arb(0)
    for n, vec in enumerate(polar):
        for m,v in vec:
            if m<=ANGULAR_HEAD:
                head[m][n]=weights[n]*enclose(v)
            else:
                arc_tail+=weights[n]*enclose(v)
    pi = arb.pi()
    arc_tail *= 3/(pi*(ANGULAR_HEAD+1))**2
    d = 1-rate**2
    # b_n <= (n+1) d r^n, and the per-degree angular agreement has modulus <= 1.
    arc_tail += d*rate**(RADIAL_HEAD+1)*((RADIAL_HEAD+2)/(1-rate)+rate/(1-rate)**2)
    scalar = weighted_angular(gamma,head[0],
                              [sum(a*b for a,b in zip(p,q)) for p,q in wrapped],count)
    gaps = []
    for m in range(1,ANGULAR_HEAD+1):
        moments = moments_for_pairs(wrapped,m)
        scalar += weighted_angular(gamma,head[m],moments,count)/(m*pi)**2
        if m<=2:
            old = moments_for_pairs(raw,m)
            gaps.append([(a-b)/(m*pi)**2 for a,b in zip(moments,old)])
    orientation = arb(0)
    for j in (1,2):
        angular = [sum(enclose(Fraction(comb(2*j,j-m),2**(j-1)))*gaps[m-1][i]
                       for m in range(1,j+1))
                   for i in range(count**2)]
        orientation += weighted_angular(gamma,[weights[n]*comb(n,j)*(-1)**(n-j) if n>=j else arb(0)
                                               for n in range(ORIENTATION_HEAD+1)],angular,count)
    shift = ORIENTATION_HEAD+2
    denom = 1-rate
    # Each shifted j-mode orientation loss is in [0,2^j].
    orientation_tail = (2*d*rate**(ORIENTATION_HEAD+1)*
                        (shift**3/denom+3*shift**2*rate/denom**2
                         +3*shift*rate*(1+rate)/denom**3
                         +rate*(1+4*rate+rate**2)/denom**4))
    upper = scalar-simplex(rate)
    improved = upper+arc_tail-(orientation-orientation_tail)
    print("rate",rational_rate,"scalar surplus lower",float((upper-arc_tail).lower()),
          "orientation reserve lower",float((orientation-orientation_tail).lower()),
          "improved upper",float(improved.upper()),flush=True)
    threshold = Fraction(8,10000) if rational_rate==Fraction(19,20) else Fraction(28,100000)
    assert upper-arc_tail>enclose(Fraction(15,100000))
    assert improved < -enclose(threshold)


if __name__ == "__main__":
    ctx.prec = 256
    widths = load_widths()
    certify(Fraction(19,20),widths)
    certify(Fraction(97,100),widths)
