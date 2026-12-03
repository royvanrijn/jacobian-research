"""Directed flat radial row and complementary spectral bounds."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import factorial
from pathlib import Path

from flint import arb, arb_mat
import numpy as np

import check_three_cell_full_row_tilts as base
import check_three_cell_full_row_two_modes as previous


RADIUS = 10
EXTERIOR_FLOOR = Fraction(11, 25)
FLOORS = ((2, Fraction(3, 10)), (4, Fraction(2, 5)),
          (5, Fraction(21, 50)), (6, Fraction(43, 100)),
          (7, EXTERIOR_FLOOR))
QUADRATURE_PANELS = 2048
DENOMINATOR = 2**44
RECEIPT = Path(__file__).with_name("three_cell_flat_row_spectral_verification.json")
CASES = (
    (Fraction(749, 1000), Fraction(751, 1000), 1, Fraction(33, 20)),
    (Fraction(799, 1000), Fraction(801, 1000), 1, Fraction(7, 4)),
    (Fraction(41, 50), Fraction(41, 50), 1, Fraction(1973, 1000)),
)


def flat_row_lower(b):
    pi = arb.pi()
    root = pi.sqrt()
    a = b*(2*pi/9).sin()
    even = ((b*(2*pi/9).cos()).erf()
            *(root*a.erf()-(1-(-a*a).exp())/a)-root*a.erfc()/2)/(4*root)
    odd = b.erf()/4-(1-(-b*b).exp())/(4*root*b)
    return (even+odd).lower()


class FlatRowQuadrature(base.FullRowQuadrature):
    def radial_moments(self, d, kappa, beta, row):
        return flat_moments(self, d, kappa, beta, row, base.enclose(EXTERIOR_FLOOR))


flat_moments = base.rescale(base.scaled_moments, "<flat full-row gamma moments>", {
    "shape = arb(power+3)/2": "shape = arb(power+2)/2",
})


def flat_tail(left, right, n, q0):
    """Trace of omitted positive radial features, relative to the full row."""
    l, u = (base.enclose(x) for x in (left, right))
    geometric_out = 2*u/(1+u**2)
    if not (q0 > 0 and n > 0 and 0 < geometric_out < 1):
        raise ValueError("The trace series needs positive denominators and geometric margins")
    pi = arb.pi()
    moment = (2/(pi*n)).sqrt()+9/(pi**2*n)
    outer_factor = moment*geometric_out**n/(2*(1+l*l)*(1-geometric_out))
    bounds = []
    for threshold,floor in FLOORS:
        radius = threshold/l
        feature = 2*u*radius**2
        ratio = feature/(n+1)
        denominator = 2*n+1-2*radius**2
        if not (0 < ratio < 1 and denominator > 0):
            continue
        inner = 8*radius*feature**n*(-radius**2).exp()/(
            q0*factorial(n)*denominator*(1-ratio))
        bounds.append((inner+outer_factor/base.enclose(floor)).upper())
    if not bounds:
        raise ValueError("The interior trace series does not meet its geometric margin")
    return min(bounds)


def flat_parts(rho, left, right, angular, row_order, first_gain, third_gain):
    low, high = map(base.enclose,(left,right))
    one = arb(1)
    row, _ = base.cubic.radial_coefficients(one,one,2*low,*angular,row_order)
    _, modes = base.cubic.radial_coefficients(one,one,2*high,*angular,row_order)
    for degree,gain in ((1,first_gain),(3,third_gain)):
        coefficient = base.enclose(gain)/(2*arb.pi())
        scale = base.normalization(degree)
        row[degree-1] += 2*low*coefficient/scale
        modes[degree] += high*coefficient/scale**2
    m1,p1 = (values[1] for values in angular)
    q0 = low*arb.pi().sqrt()*(m1-p1)
    return one,rho**2,one,2/arb.pi().sqrt(),row,modes,flat_tail(left,right,len(modes),q0)


def finite_gram(left, right):
    band = base.cubic.BAND
    angular = base.cc10.proof.spent.sharp_moments(band.mode_order)
    rho = base.enclose(left).union(base.enclose(right))
    d,kappa,beta,_,row,modes,tail = flat_parts(
        rho,left,right,angular,base.cubic.ROWS,base.cc10.INITIAL_GAIN,Fraction(0))
    rule = FlatRowQuadrature(QUADRATURE_PANELS,RADIUS,2*band.mode_order)
    tt,uu,ww = rule.radial_moments(d,kappa,beta,row)
    gram = base.restricted.centered_gram(modes,tt,uu,ww)
    return gram,tail


def spectral_case(left, right, order, bound, proposal=None):
    if left*RADIUS < 7 or order not in (1, 2):
        raise ValueError("This check uses the flat floor beyond scaled radius ten")
    gram,tail = finite_gram(left,right)
    n = gram.nrows()
    if proposal is None:
        mid = np.array([[float(gram[i,j].mid()) for j in range(n)] for i in range(n)])
        values, vectors = np.linalg.eigh(mid)
        proposal = [[round(float(x)*DENOMINATOR) for x in row]
                    for row in vectors[:,-1:-order-1:-1]]
    if len(proposal) != n or any(len(row) != order for row in proposal):
        raise ValueError("Invalid trial basis")
    directions = arb_mat(n,order,[arb(x)/DENOMINATOR for row in proposal for x in row])
    compressed, trial_gram = previous.compress(gram,directions)
    cap = arb_mat(n,n)
    for i in range(n):
        cap[i,i] = base.enclose(bound)
    pivot = previous.ldlt_margin(cap-compressed)
    image = gram*directions
    lower = previous.ldlt_margin(image.transpose()*image-2*trial_gram)
    if not base.enclose(bound)+tail < 2:
        raise ValueError("The complementary block including the tail is not subcritical")
    return {"rate": [str(left),str(right)], "order": order,
            "proposal": proposal, "finite_complement_upper": str(bound),
            "tail_upper": str(tail.upper()), "complement_pivot_lower": str(pivot),
            "section_lower_pivot": str(lower)}


def pins():
    paths=(Path(base.__file__),Path(previous.__file__))
    return base.pins() | {path.name:sha256(path.read_bytes()).hexdigest() for path in paths}


def evaluate(prices=None):
    base.ctx.prec = base.cc10.PRECISION
    floors = {}
    for threshold,floor in FLOORS:
        lower = flat_row_lower(arb(threshold))
        if not lower > base.enclose(floor):
            raise ValueError(f"Unverified flat floor at b={threshold}")
        floors[str(threshold)] = {"floor":str(floor),"enclosure":str(lower)}
    if prices is None:
        prices = (None,)*len(CASES)
    return {"source_sha256":pins(), "first_gain":str(base.cc10.INITIAL_GAIN),
            "outer_radius":RADIUS, "panels":QUADRATURE_PANELS,
            "floors":floors,
            "cases":[spectral_case(*case,proposal=trial)
                     for case,trial in zip(CASES,prices,strict=True)]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", nargs="?", const=RECEIPT, type=Path)
    args = parser.parse_args()
    retained = json.loads(args.verify.read_text()) if args.verify else None
    directions = [row["proposal"] for row in retained["cases"]] if retained else None
    observed = evaluate(directions)
    if retained is not None and observed != retained:
        raise ValueError("The flat-row spectrum differs from the retained receipt")
    print(json.dumps(observed,indent=2))


if __name__=="__main__":
    main()
