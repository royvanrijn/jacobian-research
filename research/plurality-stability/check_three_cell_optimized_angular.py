"""Directed optimized angular loss for the retained aligned-arc witnesses."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, arb_mat, ctx

import check_three_cell_compatible_polar as polar
from check_three_cell_coupled_radial import closed_arc_coefficient


HERE = Path(__file__).parent
RECEIPT = HERE / "three_cell_optimized_angular_verification.json"
ORIGINAL = HERE / "three_cell_compatible_polar_verification.json"
CUBES = (Fraction(1, 50), Fraction(1, 30), Fraction(1, 20),
         Fraction(2, 25), Fraction(1, 10))


def cube_constants(e):
    enclose = polar.original.enclose
    x = enclose(Fraction(1,3)-e)
    y = enclose(Fraction(1,3)+e)
    pi = arb.pi()
    cmin, cmax = (pi*y).cos(), (pi*x).cos()
    if not cmin > 0:
        raise ValueError("Mass cube reaches a nonpositive cosine")
    k = cmax*(1-cmin**2)/cmin
    if not k < 4:
        raise ValueError("Expected the interior tangent to apply throughout the cube")
    amin, amax = x.sin_pi()/pi, y.sin_pi()/pi
    ratio = amax/amin
    weights = (amax/cmin)/(amin/cmax)
    centered_factor = 1 + (weights-1)**2/4
    denominator = 2*(3*ratio+ratio*(ratio-1/ratio)**2)
    coercivity = pi**2*amin**6*cmin**2/(amax**4*centered_factor*denominator)
    if not coercivity > 0:
        raise ValueError("Mass cube does not give a positive closure bound")
    return {"epsilon": str(e), "K_upper": str(k.upper()),
            "width_loss_lower": str(coercivity.lower())}


def upper_k(a,b):
    if not all(c > 0 for c in (*a,*b)):
        return arb(4)
    values=[]
    for c,d in zip(a,b,strict=True):
        values.extend((d/c*(1-c*c),c/d*(1-d*d)))
    return min(arb(4),max(k.upper() for k in values))


def optimized_panel_loss(rho, survival, widths):
    """Lower lost angular energy on the exact annuli.

    All integrated kernels use normalized Gamma(3/2) shell masses.
    Their underlying unnormalized rank-one functions are ordered
    pointwise, which justifies subtracting the shared old kernel.
    """
    pi=arb.pi()
    variance=1-rho**2
    p=tuple(tuple(map(polar.original.enclose,row)) for row in widths)
    caps=tuple(tuple(x.sin_pi()/pi for x in row) for row in p)
    cosines=tuple(tuple((pi*x).cos() for x in row) for row in p)
    root=[(-polar.original.enclose(a).log()).nonnegative_part().sqrt()
          for a in survival[:-1]]
    u2,u6=1/arb(2).sqrt(),1/arb(6).sqrt()
    basis=arb_mat([[u2,u6],[-u2,u6],[0,-2*u6]])
    gram_head=[basis.transpose()*polar.gram(a)*basis for a in caps]
    old=polar.shell_masses(survival,1,1-rho)
    old_weight=pi*rho*(1-rho)/(2*(1+rho)**2)
    pair,residual=arb(0),arb(0)
    for i,wi in enumerate(old):
        for j in range(i+1,len(old)):
            gamma=max(polar.pair_penalty(caps[i],caps[j]),
                      polar.sharp_pair_penalty(caps[i],caps[j],basis,gram_head[i],gram_head[j]))
            if not gamma > 0:
                continue
            k=upper_k(cosines[i],cosines[j])
            rate=1+k*rho/4
            scale=variance/rate
            def mass(index):
                a=(root[index]**2/scale).gamma_upper(arb(3)/2,regularized=1)
                if index + 1 == len(root):
                    return a
                return a-(root[index+1]**2/scale).gamma_upper(arb(3)/2,regularized=1)
            sep=(root[j]-root[i+1]).nonnegative_part() if j>i+1 else arb(0)
            entry=pi*rho*variance/(2*rate**3)*mass(i)*mass(j)*(k*rho/(4*variance)*sep**2).exp()
            pair += 2*gamma*max(arb(0),entry.lower())
            difference=(entry-old_weight*wi*old[j]).lower()
            residual += 2*gamma*max(arb(0),difference)
    shared,*_=polar.shared_first_loss(rho,survival,widths)
    return pair.lower(),(shared+residual).lower()


def small_amplitude_control():
    """Test the cooperative two-mode bound on the DG40 profile at 0.99."""
    rho_exact = Fraction(99, 100)
    exponents = (0, 1, 4, 16, 64, 256, 1024)
    coeffs = tuple(Fraction(n, 1000) for n in (27, 37, 74, 181, 145, 1000))
    coeffs = (-sum(c/(1+n) for c,n in zip(coeffs, exponents[1:], strict=True)), *coeffs)
    arc = closed_arc_coefficient(rho_exact, exponents, coeffs)
    to_ball = polar.original.enclose
    rho = to_ball(rho_exact)
    variance = 1-rho**2
    kappa = arb(3)/4
    c = kappa*rho/4
    coeffs = tuple(map(to_ball, coeffs))

    def scaled_second_derivative(product):
        delta = product-c**2
        angle = (c/product.sqrt()).acos()
        # The second derivative in the angular exponential exponent.
        return variance*rho**2*((4*product+11*c**2) -
            (9*product*c+6*c**3)*angle/delta.sqrt())/delta**3

    difference = arb(0)
    for n,x in zip(exponents, coeffs, strict=True):
        for m,y in zip(exponents, coeffs, strict=True):
            diagonal = 1+(n+m)*variance
            crossed = (1+n*variance)*(1+m*variance)
            difference += x*y*(scaled_second_derivative(diagonal)
                                 -scaled_second_derivative(crossed))
    loss = ((kappa+1)*arb(1).exp()/16)*difference
    arc_upper = to_ball(Fraction(arc["exact_arc_quadratic_coefficient"][1]))
    secant_lower = to_ball(Fraction(arc["corrected_exact_arc_coefficient"][0]))
    if not (loss > arc_upper and secant_lower > 0):
        raise ValueError("The fixed small-amplitude control lost its established scope")
    return {"rate": str(rho_exact), "arc_coefficient_upper": str(arc_upper.upper()),
            "secant_coefficient_lower": str(secant_lower.lower()),
            "cooperative_loss_lower": str(loss.lower()),
            "cooperative_coefficient_upper": str((arc_upper-loss).upper())}


def third_mode_margin():
    epsilon = arb(1)/1000
    low, high = arb(1)/3-epsilon, arb(1)/3+epsilon
    pi = arb.pi()
    cmin, cmax = (pi*high).cos(), (pi*low).cos()
    k2 = cmax*(1-cmin**2)/cmin
    tau = pi*epsilon/low.sin_pi()
    quotient = 4+4*pi*epsilon*(arb(3)/2+cmax)
    separated = arb(16)/7+16*tau+2*(quotient-4)+8*tau**2
    close = max(((arb(72)/7)*tau**2).upper(),
                ((9*quotient*tau+quotient**2)/8).upper())
    k3 = max(separated.upper(), close)
    margin = 3-3*k2**2/4-k3
    if not margin > 0:
        raise ValueError("The third-mode extraction has no certified gain")
    return {"epsilon": "1/1000", "margin_lower": str(margin.lower())}


def pins():
    paths = (Path(polar.__file__), polar.INPUT, ORIGINAL,
             HERE / "check_three_cell_coupled_radial.py")
    return {path.name:sha256(path.read_bytes()).hexdigest() for path in paths}


def evaluate():
    ctx.prec=polar.PRECISION
    input_data=json.loads(polar.INPUT.read_text())
    rows=[]
    for record in input_data["witnesses"]:
        r=Fraction(record["rate"])
        survival,widths=polar.parse_witness(record)
        polar.validate_profile(survival,widths)
        rho=polar.original.enclose(r)
        delta,_=polar.polar_head(rho,record["order"],survival,widths)
        pair,shared=optimized_panel_loss(rho,survival,widths)
        old_shared,old_pair,old_second=polar.shared_first_loss(rho,survival,widths)
        if not (delta > 0 and delta < pair and delta < shared):
            raise ValueError("Optimized angular loss did not separate the witness")
        if not shared > old_shared+old_pair+old_second:
            raise ValueError("Optimized extraction did not improve the prior bound")
        rows.append({"rate":str(r),"aligned_excess":str(delta),
                     "prior_two_mode_loss_lower":str((old_shared+old_pair+old_second).lower()),
                     "optimized_pair_loss_lower":str(pair),
                     "optimized_shared_loss_lower":str(shared),
                     "optimized_pair_excess_upper":str((delta-pair).upper()),
                     "optimized_shared_excess_upper":str((delta-shared).upper())})
    return {"source_sha256":pins(),"cubes":[cube_constants(e) for e in CUBES],"witnesses":rows,"small_amplitude_control":small_amplitude_control(),
            "third_mode": third_mode_margin()}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", nargs="?", const=RECEIPT, type=Path)
    args=parser.parse_args()
    observed=evaluate()
    if args.verify and observed!=json.loads(args.verify.read_text()):
        raise ValueError("The optimized loss replay differs from the retained receipt")
    print(json.dumps(observed,indent=2))


if __name__=="__main__":
    main()
