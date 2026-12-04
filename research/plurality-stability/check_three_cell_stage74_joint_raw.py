"""Directed first-tilt remainder and joint raw-ratio bounds at stage 74."""
from fractions import Fraction
from itertools import combinations
from math import factorial
from unittest.mock import patch

from flint import arb, arb_poly, ctx

import check_three_cell_stage74_wide_angular as stage74

PRECISION = 128
LIMIT = 16


def exact(value):
    return arb(value.numerator)/value.denominator


def square(x):
    return x**2 if x >= 0 or x <= 0 else (x**2).nonnegative_part()


def centered_remainder_bound():
    """Bound the quadratic remainder on the full centered mass triangle."""
    ctx.prec = PRECISION
    pi = arb.pi()
    slope, chi = arb(4)/5, arb(9)/125
    sine = arb(3).sqrt()/2
    constant = (sine, arb(1)/2, sine, -arb(1)/2)
    derivative = (pi/2, -pi*sine, -pi, -2*pi*sine)
    weight = ((1+slope)/2, (1-slope)/2, chi/8, -chi/8)
    mean_cost = exact(stage74.FIRST)+5*slope/4+2*(1-slope)-27*chi/16
    slack = mean_cost-sum(c*square(d) for c,d in zip(weight,derivative,strict=True))
    if not slack>0:
        raise ValueError(f"Nonpositive signed mean slack: {slack}")
    covector = [c*d for c,d in zip(weight,derivative,strict=True)]
    cos_series = arb_poly([arb((-1)**(j+1))/factorial(2*j+2) for j in range(19)])
    sin_series = arb_poly([arb((-1)**(j+1))/factorial(2*j+3) for j in range(19)])
    error = arb(0, arb(1)/2**64)
    angular_cap = 4*pi/3
    if not (angular_cap**38/factorial(40)<arb(1)/2**64
            and angular_cap**39/factorial(41)<arb(1)/2**64):
        raise ValueError("Unverified sine remainder")

    def quotient(x):
        # The true argument is in [-1/3, 2/3]; the ball may slightly overrun it.
        vector=[]
        for k,start in ((pi,0),(2*pi,2)):
            z=k*x
            a=cos_series(square(z))+error
            b=z*sin_series(square(z))+error
            sn,cs=constant[start:start+2]
            vector.extend((k*k*(sn*a+cs*b), k*k*(cs*a-sn*b)))
        return vector

    def cell_bound(angle, radius):
        c, s = angle.cos_pi(), angle.sin_pi()
        a, b = c/arb(6).sqrt(), s/arb(2).sqrt()
        directions=(2*a, -a+b, -a-b)
        length=-radius/(3*directions[2])
        entries=[[square(u)*b for b in quotient(length*u)] for u in directions]
        linear=[sum(a*b for a,b in zip(row,covector,strict=True)) for row in entries]
        positive=sum(max(arb(0), c)*square(b) for row in entries
                     for c,b in zip(weight,row,strict=True))
        centered=sum(square(a-b) for a,b in combinations(linear,2))/(3*slack)
        return (positive+centered).upper()

    stack=[(Fraction(0),Fraction(1,3),Fraction(0),Fraction(1),0)]
    upper=arb(0)
    leaves=0
    attained_depth=0
    while stack:
        alo,ahi,rlo,rhi,depth=stack.pop()
        v=cell_bound(exact(alo).union(exact(ahi)),exact(rlo).union(exact(rhi)))
        if v<arb(LIMIT):
            upper=max(upper,v)
            leaves+=1
            attained_depth=max(attained_depth,depth)
            continue
        if depth>=24:
            raise ValueError(f"Uncovered angular-width cell {(alo,ahi,rlo,rhi)}: {v}")
        if 3*(ahi-alo)>=rhi-rlo:
            mid=(alo+ahi)/2
            stack.extend(((alo,mid,rlo,rhi,depth+1),(mid,ahi,rlo,rhi,depth+1)))
        else:
            mid=(rlo+rhi)/2
            stack.extend(((alo,ahi,rlo,mid,depth+1),(alo,ahi,mid,rhi,depth+1)))
    return upper, leaves, attained_depth

RAW_CAPS = (
    (Fraction(17, 100), Fraction(1752, 1000)),
    (Fraction(1, 5), Fraction(1680, 1000)),
    (Fraction(9, 40), Fraction(1628, 1000)),
    (Fraction(49, 200), Fraction(1591, 1000)),
)
RAW_PRICES = (Fraction(83, 25), Fraction(251, 100), Fraction(1, 5))


def raw_ratio_bounds(stage, data):
    """Use the live norm, balance, modal projection and pointwise radius together."""
    _, sq, r, _, _, _, _, phi, center, _, _, _, _, _, _, row, _ = data
    eta, modal_price, balance_price = map(exact, RAW_PRICES)
    norm_cap = 1 + exact(Fraction(stage["squared_ratio_upper"]))
    sqrt_pi = arb.pi().sqrt()
    r2 = sq(r)
    d = 1-r2
    if not all(c > 0 for c in row.coeffs()):
        raise ValueError("The core row coefficients must be positive")
    core_ratio = (8/(sqrt_pi*row[0])).upper()
    tail_ratio = 20*(-100*r2).exp()/(sqrt_pi*exact(Fraction(11, 25)))
    if not (eta > core_ratio and eta > tail_ratio):
        raise ValueError("Unverified positivity of the capped quadratic coefficient")

    panels, cutoff = 8000, 6
    edges = [arb(cutoff*j)/panels for j in range(panels+1)]
    survival = [(-d*sq(y)).exp()/d for y in edges]
    tail_mass = survival[-1]
    tail_phi = abs(center)*tail_mass + sum(
        abs(c)*arb(cutoff**2).gamma_upper(arb(j+2)/2)
        for j,c in enumerate(phi.coeffs()))
    radii = [((arb(2)/3).sqrt()/exact(a)).upper() for a,_ in RAW_CAPS]
    integrals = [2*radius*(abs(modal_price)*tail_phi+abs(balance_price)*tail_mass)
                 for radius in radii]

    for index,(lo,hi) in enumerate(zip(edges,edges[1:])):
        y = lo.union(hi).nonnegative_part()
        exp = (-r2*sq(y)).exp()
        quadratic = max(arb(0),(y*exp*(eta*row(y)/4-2/sqrt_pi)).lower())
        linear = abs(modal_price*(phi(y)*exp-center)+balance_price).upper()
        mass = (survival[index]-survival[index+1]).upper()
        for i,radius in enumerate(radii):
            if quadratic == 0 or linear >= quadratic*radius:
                support = (2*linear*radius-quadratic*sq(radius)).upper()
            else:
                support = (sq(linear)/quadratic).upper()
            integrals[i] += mass*support

    results = []
    for (amplitude,target),value in zip(RAW_CAPS,integrals,strict=True):
        bound = (eta*norm_cap-2*modal_price+value).upper()
        if not bound < exact(target):
            raise ValueError(f"Unverified raw-ratio cap at {amplitude}: {bound}")
        results.append((amplitude,target,bound))
    return results


def first_stall_control(data):
    """Replay only the first sweep obstruction with the new raw-square coefficient."""
    capped = list(data)
    capped[10] = arb(LIMIT)
    raw_bin = (Fraction(1), Fraction(103, 100))
    prices = (Fraction(1036, 10000), Fraction(-298, 10000), Fraction(3946, 10000))
    with (patch.object(stage74.prior.c, "angular_bonus", stage74.wide_angular),
          patch.object(stage74.prior, "MARGIN", Fraction(1, 100000))):
        return stage74.prior.compare(
            tuple(capped), Fraction(87, 1000), Fraction(9, 100), 12000,
            [(*raw_bin,*prices)])


def main():
    print("Centered first-tilt remainder bound",*centered_remainder_bound(),flush=True)
    stage, _ = stage74.read_receipt()
    with patch.object(stage74.prior.c,"F1",stage74.FIRST):
        data = stage74.prepare(stage)
    for amplitude,target,bound in raw_ratio_bounds(stage,data):
        print("Amplitude >=",amplitude,"raw ratio <",target,"enclosure",bound,flush=True)
    print("First-stall bin margin with unchanged angular charge",first_stall_control(data),flush=True)


if __name__ == "__main__":
    main()
