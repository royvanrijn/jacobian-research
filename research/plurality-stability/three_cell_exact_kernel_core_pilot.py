"""Integrated-kernel polar-grid pilot and directed projection obstruction."""

import argparse
from fractions import Fraction
from itertools import combinations, permutations, product
from math import acos, log, pi

import numpy as np
from flint import arb, ctx
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix
from scipy.special import roots_legendre

from check_three_cell_antipodal_centroid_reserve import first_tail


ANNULI = 2
SECTORS = 12


def integrated_kernel(rate, quadrature):
    d = 1-rate**2
    cuts = [(-log(1-i/ANNULI))**.5 for i in range(ANNULI)]+[28**.5]
    nodes, weights = roots_legendre(quadrature)
    radial = []
    for lower, upper in zip(cuts[:-1], cuts[1:], strict=True):
        points = (nodes+1)*(upper-lower)/2+lower
        radial.append((points, weights*(upper-lower)*points))

    width = 2*pi/SECTORS
    angular_points = np.r_[width*(nodes-1)/2, width*(nodes+1)/2]
    angular_weights = (
        np.tile(weights*width/2, 2)*(width-np.abs(angular_points))/(4*pi*pi)
    )
    integrals = np.zeros((ANNULI, ANNULI, SECTORS))
    for j,k in product(range(ANNULI), repeat=2):
        x, x_weights = radial[j]
        y, y_weights = radial[k]
        param = 2*rate*x[:, None]*y[None, :]/d
        base = np.exp(-(x[:, None]**2+y[None, :]**2)/d+param)
        base *= x_weights[:, None]*y_weights[None, :]/d
        for ell in range(SECTORS):
            shift = width*ell
            exponent = np.cos(shift+angular_points)-1
            q = np.exp(param[:, :, None]*exponent[None, None, :]) @ angular_weights
            integrals[j,k,ell] = np.sum(q*base)

    panels = np.arange(ANNULI*SECTORS)
    annulus, sector = panels//SECTORS, panels%SECTORS
    return integrals[annulus[:, None], annulus[None, :],
                     (sector[:, None]-sector[None, :])%SECTORS]


def numeric_search(rate, quadrature, time_limit):
    kernel = integrated_kernel(rate, quadrature)
    count = ANNULI*SECTORS
    pairs = list(combinations(range(count), 2))
    sectors_per_label = SECTORS//3
    references = {
        tuple(perm[((i%SECTORS+phase)%SECTORS)//sectors_per_label] for i in range(count))
        for perm in permutations(range(3))
        for phase in range(SECTORS)
    }
    reference = np.arange(count)%SECTORS//sectors_per_label
    simplex_on_grid = np.sum(kernel[reference[:, None] == reference[None, :]])
    simplex = 1/3+3*(acos(-rate)**2-acos(rate/2)**2)/(4*pi*pi)

    objective = np.r_[np.zeros(count*3), np.repeat([-2*kernel[i,j] for i,j in pairs], 3)]
    rows = count+3+len(references)+6*len(pairs)
    constraints = lil_matrix((rows, len(objective)))
    lower = np.full(rows, -np.inf)
    upper = np.zeros(rows)
    row = 0
    for i in range(count):
        constraints[row, 3*i:3*i+3] = 1
        lower[row] = upper[row] = 1
        row += 1
    for i in range(3):
        constraints[row, i:3*count:3] = 1
        lower[row] = upper[row] = count//3
        row += 1
    # The closest simplex orientation is one of these grid orientations.
    # Require mismatch on at least two panels to every such reference.
    for ref in sorted(references):
        for i,j in enumerate(ref):
            constraints[row, 3*i+j] = 1
        upper[row] = count-2
        row += 1
    for k,(i,j) in enumerate(pairs):
        for label in range(3):
            both = 3*count+3*k+label
            constraints[row,both] = 1
            constraints[row,3*i+label] = -1
            row += 1
            constraints[row,both] = 1
            constraints[row,3*j+label] = -1
            row += 1

    result = milp(
        objective,
        integrality=np.r_[np.ones(3*count), np.zeros(3*len(pairs))],
        bounds=Bounds(0,1),
        constraints=LinearConstraint(constraints.tocsc(), lower, upper),
        options={"time_limit": time_limit, "mip_rel_gap": 1e-6},
    )
    print("rate", rate, "status", result.message)
    if result.x is not None:
        print("best grid competitor", -result.fun+np.trace(kernel),
              "numerical dual upper", -result.mip_dual_bound+np.trace(kernel))
    print("aligned simplex quadrature", simplex_on_grid, "exact simplex", simplex)


def verify_projection():
    ctx.prec = 128
    half = first_tail(Fraction(1,2))
    lower = 2*(first_tail(Fraction(1))-half)
    upper = 2*half
    angle = arb.pi()/SECTORS
    retained = (lower**2+upper**2)*(angle.sin()/angle)**2/4
    lost = 1-retained
    if not lost > arb("0.09858"):
        raise ValueError("The projection error bound missed its enclosure")

    print("Lost linear Hermite energy", lost)
    for numerator, denominator, floor in ((9,10,"0.05914"), (19,20,"0.06243")):
        rate = arb(numerator)/denominator
        charge = 2*rate*lost/3
        if not charge > arb(floor):
            raise ValueError("The required generic numerical charge is too small")
        print(Fraction(numerator,denominator), "minimum generic projection charge", charge)

    if not arb(16)/(3*arb(1).exp()) < 2:
        raise ValueError("The universal quadratic twist upper bound failed")


def verify_winner_chart():
    delta = arb(1)/10**6
    pi = arb.pi()
    junction_radius = arb(1)/100
    phi0 = 1/(2*pi).sqrt()
    strip_density = phi0**2*(-arb(401)/200).exp()
    if not delta < strip_density/10:
        raise ValueError("The winner price strip is too short")

    for num, den, width, slope_cap in (
        (9,10,Fraction(3,2000),Fraction(1,100)),
        (19,20,Fraction(1,500),Fraction(13,1000)),
    ):
        rate = arb(num)/den
        d = 1-rate**2
        scale = rate/d.sqrt()
        radius = arb(3)
        H = arb(width.numerator)/width.denominator
        Cbeta = 2*(arb(401)/200).exp()/d+2*phi0*scale/strip_density
        score_error = delta*(2*(radius**2/2).exp()/d+Cbeta)

        def score_lower(a):
            probability = (-(2*scale*a)/arb(2).sqrt()).erfc()/2
            return (probability-arb(1)/2)/2

        third_distance = arb(3).sqrt()/(2*125)-H/2
        if not (score_lower(H)>score_error
                and score_lower(third_distance)>score_error
                and score_lower(junction_radius/2)>score_error):
            raise ValueError("The score error does not fit the strip chart")

        def derivative_error(bound):
            return (2*delta*(bound**2/2).exp()/d
                    *(bound+((-arb(1)).exp()/d).sqrt()))

        derivative = derivative_error(radius)
        normal_floor = scale*phi0*(-(scale*H)**2/2).exp()-derivative
        tangent_cap = scale**2*H/pi+derivative
        if not (normal_floor>0
                and tangent_cap<normal_floor*arb(slope_cap.numerator)/slope_cap.denominator):
            raise ValueError("The pair chart is not suitably transverse")

        reference_gain = scale*3/(4*pi.sqrt())
        center_offset = arb(2).sqrt()*delta*(2/d+Cbeta)/reference_gain
        contraction = (2*scale**2*junction_radius
                       +arb(2).sqrt()*derivative_error(junction_radius))/reference_gain
        if not (contraction<1 and center_offset+contraction*junction_radius<junction_radius):
            raise ValueError("The central triple map is not contractive")
        print(Fraction(num,den), "score strip", width, "slope cap", slope_cap,
              "junction contraction upper", contraction.upper())

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--numeric", choices=("0.9","0.95"))
    parser.add_argument("--quadrature", type=int, default=64)
    parser.add_argument("--time-limit", type=float, default=60)
    args = parser.parse_args()
    verify_projection()
    verify_winner_chart()
    if args.numeric is not None:
        numeric_search(float(args.numeric), args.quadrature, args.time_limit)


if __name__ == "__main__":
    main()
