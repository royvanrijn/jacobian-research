"""Directed cap action deduction on the existing .95 shifted midpoint input."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from flint import arb, arb_mat, ctx

from check_three_cell_local_aligned_obstruction import aligned_coefficient, quadrant_integrals
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_shifted_midpoint import (
    TRIAL, difference_comparison, fixture, gamma_masses, midpoint_reserves, radial_weights,
)

OSCILLATIONS = tuple(Q(j,100) for j in range(1,50))
HEAD = 260


def cap_intervals(p,q):
    # Either radius can supply the score path.
    width = max(min(p),min(q))
    difference = tuple(a-b for a,b in zip(p,q,strict=True))
    oscillation = max(difference)-min(difference)
    if not oscillation or not width:
        return ()
    intervals = []
    for b in OSCILLATIONS:
        theta = min(Q(2,5),(1-b)/2)
        K = max(2/(1-b),(1-b)/(Q(1,2)-b))
        need = 3*(1-theta)/(4*theta*(1-b))+(2+K)*theta
        left,right = oscillation/(3*b),width/(2*need)
        if left < right:
            intervals.append((left,right))
    out = []
    for lo,hi in sorted(intervals):
        if out and lo <= out[-1][1]:
            out[-1] = (out[-1][0],max(out[-1][1],hi))
        else:
            out.append((lo,hi))
    return out


def first_deficit(p, q, basis):
    """The DG34 matrix witness, yielding a nonnegative lower bound."""
    if min(*p,*q) == 0:
        return arb(0)
    a,b = ([enclose(value).sin_pi()/arb.pi() for value in w] for w in (p,q))
    squared_a,squared_b = ([value**2 for value in w] for w in (a,b))

    def gram(squared):
        return arb_mat([[squared[i] if i==j else
                        (squared[3-i-j]-squared[i]-squared[j])/2
                        for j in range(3)] for i in range(3)])

    A,B = (basis*gram(v)*basis.transpose() for v in (squared_a,squared_b))
    assert A.det()>0 and B.det()>0
    h = (A.det()*B.det()).sqrt()
    AB = A*B
    F = (AB[0,0]+AB[1,1]+2*h).sqrt()
    X = (B+A.inv()*h)*(1/F)
    X,Y = (basis.transpose()*v*basis for v in (X,X.inv()))

    def support(matrix, squared):
        return sum((2*matrix[i,i]+matrix[(i+1)%3,(i+2)%3]).nonnegative_part()*value
                   for i,value in enumerate(squared))

    return (sum(x*y for x,y in zip(a,b,strict=True))
            -(support(X,squared_a)+support(Y,squared_b))/2).nonnegative_part()


def caps_on_fixture(rate, edges, widths):
    r = enclose(rate)
    d = 1-r**2
    masses = gamma_masses(edges, d, HEAD)
    weights = radial_weights(d,r,HEAD)
    result = first = arb(0)
    first_masses = gamma_masses(edges,1-r,1)[1]
    first_scale = arb.pi()*r*(1-r)/(2*(1+r)**2)
    s2,s6 = 1/arb(2).sqrt(),1/arb(6).sqrt()
    basis = arb_mat([[s2,-s2,0],[s6,s6,-2*s6]])
    pairs = 0
    for i, p in enumerate(widths):
        for j,q in enumerate(widths[:i]):
            intervals = cap_intervals(p,q)
            pairs += int(bool(intervals))
            factor = enclose(sum((a-b)**2 for a,b in zip(p,q,strict=True))/6)
            derivative_charge = arb(0)
            for lo,hi in intervals:
                l,h = (2*enclose(lo)).cos_pi(), (2*enclose(hi)).cos_pi()
                assert 1>l>h>0
                derivative_charge += factor*(l-h)/2
                lp,hp = l,h
                for n in range(1,HEAD+1):
                    result += factor*weights[n]*masses[n][i]*masses[n][j]*(lp-hp)
                    lp *= l
                    hp *= h
            retained = (first_deficit(p,q,basis)-derivative_charge).nonnegative_part()
            first += 2*first_scale*first_masses[i]*first_masses[j]*retained
    print("Unordered ring pairs paid", pairs,flush=True)
    return result, first



def explicit_cap_limit():
    """Compare the largest allowed cap coverage with the LO1 radial trial."""
    rate = enclose(Q(49, 50))
    last_cap = 1 / (6 * (2 * arb(3).sqrt() - arb(3) / 4))
    reflected = rate * (2 * last_cap).cos_pi()
    Z_rate, _, _ = quadrant_integrals(rate)
    Z_reflected, _, _ = quadrant_integrals(reflected)
    deduction = 2 * ((rate - 1) * Z_rate - (reflected - 1) * Z_reflected) / 3
    aligned = aligned_coefficient((1 - rate**2).sqrt())
    assert deduction < enclose(Q(1, 10))
    assert aligned > enclose(Q(71, 500))
    print("Explicit cap range at .98 gives quadratic deduction below", deduction.upper())
    print("Aligned quadratic coefficient above", aligned.lower())


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--linked", action="store_true", help="Also replay the shifted midpoint bound.")
    args = cli.parse_args()
    ctx.prec = 192
    explicit_cap_limit()
    rate, edges, widths = fixture(TRIAL)
    assert rate==Q(19,20)
    cap, first = caps_on_fixture(rate,edges,widths)
    print("Compatible cap gain lower",cap.lower(),flush=True)
    print("Additional first-mode gain lower",first.lower(),flush=True)
    assert cap > enclose(Q(357,10**7))
    assert first > enclose(Q(275,10**7))
    assert cap+first > enclose(Q(632,10**7))
    if args.linked:
        r = enclose(rate)
        _, difference, tail = difference_comparison(r,edges,widths)
        reserve2, _ = midpoint_reserves(r,edges,widths)
        point = difference+tail-reserve2-cap-first
        print("Order-two midpoint with angular deduction upper",point.upper(),flush=True)
        assert point < -enclose(Q(6,10**6))
