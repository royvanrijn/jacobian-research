"""Directed multi-tilt comparison with ordinary balance in a hybrid row norm."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
import json
import lzma
from math import comb, factorial
from pathlib import Path
from unittest.mock import patch

from flint import arb, arb_poly, ctx
import numpy as np

import check_three_cell_cubic_tilt_comparison as cubic
import check_three_cell_restricted_profile_rho75 as restricted
import check_three_cell_conditional_central_shift_bootstrap as conditional
import check_three_cell_central_shift_bootstrap as central
import check_three_cell_shifted_reference_central_shift as shifted
from sharper_hermite_radial_quadrature import HermiteQuadrature


SCALED_RADIUS = cubic.SCALED_RADIUS
rescale = cubic.rescale_source


def row_tail_checks():
    """Constants in the folded even-moment argument."""
    # The negative folded part starts at 2/9.
    assert (2*arb.pi()/9).cos()**2 < arb(3)/5
    assert (arb(31)/400)*((-arb.pi()**2/25).exp()-(-arb(8)/5).exp()) > arb(1)/30


def hybrid_scaled_moments(self, d, kappa, beta, row):
    return scaled_moments(self, d, kappa, beta, row,
                          1/(30*kappa.sqrt().upper()))


scaled_moments = rescale(
    restricted.hybrid_moments, "<full-row scaled hybrid Gram>", {
        "exponents = (beta, arb(1), 1-kappa)":
            "exponents = (beta, beta-kappa, beta-2*kappa)",
        "endpoint = previous_x if exponent >= 0 else x\n                height = 8*d*(-exponent*endpoint**2).exp()/previous_value":
            "height = 8*d*max((-exponent*previous_x**2).exp().upper(), "
            "(-exponent*x**2).exp().upper())/previous_value",
        "outer_exponent = 1+(2-column)*kappa":
            "outer_exponent = beta+(1-column)*kappa",
    },
)


class FullRowQuadrature(HermiteQuadrature):
    radial_moments = hybrid_scaled_moments


def raw_trial_tail(coefficients, center, kappa, radius):
    c = 1/(30*kappa.sqrt().upper())
    low = radius**2
    degree = len(coefficients)-1
    abs_polynomial = central.poly([abs(coefficient) for coefficient in coefficients], radius)
    exponent = 1+2*kappa
    power = arb(degree)+arb(5)/2
    # The caller multiplies by 32*tilt/norm. With w(y)=c/y
    # the exact density for the square is 2*tilt*y^4 exp(-y²)/(c²*norm).
    center_part = low.gamma_upper(arb(5)/2)*center**2
    polynomial_part = ((exponent*low).gamma_upper(power)*abs_polynomial**2
                       /(low**degree*exponent**power))
    return (center_part+polynomial_part)/(16*c**2)


def weight_ratio_cap(tilt, row_zero, kappa, radius):
    c = 1/(30*kappa.sqrt().upper())
    if not kappa*radius**2 >= 1:
        raise ValueError("The exterior tilted ratio need not be decreasing")
    inner = (4*tilt/row_zero).upper()
    if not (tilt/c*radius**2*(-kappa*radius**2).exp()).upper() <= inner:
        raise ValueError("The interior density bound does not cover the exterior")
    return inner


def mean_ratio_domain(raw, mean, optimum):
    remainder = raw-mean**2
    if remainder > 0:
        return max((mean/remainder.sqrt()).upper(), optimum.upper()), False
    return optimum.upper(), True


full_stage = rescale(
    central.local_stage, "<full-row trial stage>", {
        "arb.pi()*d*d.sqrt()/(2*(1-kappa).sqrt())-1": "None",
        "    assert chi>0\n": "",
        "radius=arb(12)": f"radius=arb({SCALED_RADIUS})",
        "tail=2*center**2*monomial_tail(0,1-kappa)+2*magnitude**2*monomial_tail(2*order,beta)/radius**(2*order)":
            "tail=raw_trial_tail(coefficients,center,kappa,radius)",
        "(-(1-kappa)*x*x).exp()": "(-(1-2*kappa)*x*x).exp()",
        "(chi*upper_raw/(1+chi)).sqrt().upper()": "upper_raw.sqrt().upper()",
        "B=(4*d*tilt/row[0]).upper()":
            "B=weight_ratio_cap(tilt,row[0],kappa,radius)",
        "mu_mean_upper=upper_float(mean_profile))":
            "mu_mean_upper=upper_float(mean_profile),"
            "priced_bounds=priced_bounds(row,coefficients,center,norm,kappa,radius,max_amplitude,h))",
    },
)
full_stage.__globals__.update(raw_trial_tail=raw_trial_tail, weight_ratio_cap=weight_ratio_cap)


full_gain = rescale(
    conditional.central_gain, "<full-row conditional gain>", {
        "    bound = chi.sqrt().upper()": "    bound, weak_tail = mean_ratio_domain(raw,mean,optimum)",
        "    def slab(left, right):": "    def slab(left, right, exterior=False):",
        "        if left > 0:": "        if left > 0 and not exterior:",
        "        upper_mean = min(mean, (right * (raw/(1 + right**2)).sqrt()).upper())":
            "        upper_mean = min(mean, raw.sqrt().upper()) if exterior else "
            "min(mean, (right * (raw/(1 + right**2)).sqrt()).upper())",
        "    if lo == hi:": "    tail_gain = slab(hi, hi, weak_tail)\n    if lo == hi:",
        "max(fallback, slab(lo, hi))": "max(fallback, min(tail_gain, slab(lo, hi)))",
        "max(fallback, min(slab(left, right) for left, right in zip(edges, edges[1:])))":
            "max(fallback, min(tail_gain, *(slab(left,right) for left,right in zip(edges,edges[1:]))))",
    },
)
full_gain.__globals__["mean_ratio_domain"] = mean_ratio_domain


full_shift_initialize = rescale(
    shifted.initialize, "<full-row shift initialize>", {
        "(chi*upper_raw/(1+chi)).sqrt().upper()": "upper_raw.sqrt().upper()",
    },
)




TILTS = (3, 5, 7, 9)
PRICE_PANELS = 1024
RECEIPT = Path(__file__).with_name("three_cell_full_row_tilts_verification.json.xz")
enclose = cubic.anchor.enclose
cc10 = cubic.cc10


def pins():
    paths = (Path(cubic.__file__), Path(restricted.__file__), Path(shifted.__file__))
    return cubic.pins() | {
        path.name: sha256(path.read_bytes()).hexdigest() for path in paths
    }


def normalization(order):
    return ((arb(order)+2)/2).gamma()


def gain_scale(rho, order):
    angular = sum(Fraction(comb(order,j),(order-2*j)**2)
                  for j in range((order+1)//2))
    return (4*rho**(order-1)*normalization(order)**2*enclose(angular)
            /(arb.pi()*factorial(order)))


def propose_prices(row, coefficients, center, norm, kappa, amplitude, slope):
    # Floating-point optimization only proposes rational prices.
    from scipy.optimize import minimize

    x = np.arange(1,6001,dtype=float)*.001
    shape = np.polynomial.polynomial.polyval(x,[float(c.mid()) for c in coefficients])
    den = np.polynomial.polynomial.polyval(x,[float(c.mid()) for c in row])
    cb,nb,kb = float(center.mid()),float(norm.mid()),float(kappa.mid())
    balance = 2*x*np.exp(-(1-kb)*x*x)
    feature = balance*(np.exp(-kb*x*x)*shape-cb)/np.sqrt(nb)
    j_density = x*x*den*np.exp(-x*x)/2
    radius = np.sqrt(2/3)
    ap = float(amplitude)
    residual = float((1+slope**2).mid())

    result = {}
    for order in TILTS:
        tilt = 2*x**(order+1)*np.exp(-x*x)/float(normalization(order).mid())
        def cost(prices):
            lam, sig, xi = prices
            a = tilt-lam*j_density
            b = ap*np.abs(2*sig*feature+xi*balance)
            length = np.where(a<0,np.minimum(radius,b/np.maximum(-2*a,1e-300)),radius)
            return (lam*residual-2*sig)*ap**2+(length*(a*length+b)).sum()*.001

        constraints = [dict(type="ineq",fun=lambda p:residual*p[0]-2*p[1])]
        proposed = minimize(cost,[3,1,0],bounds=[(0,None),(0,None),(None,None)],
                            constraints=constraints,method="SLSQP")
        values = tuple(Fraction(round(float(v)*2**18),2**18) for v in proposed.x)
        lam, sig, xi = values
        # The nondecreasing amplitude envelope also handles any negative
        # quadratic coefficient by using zero as its upper bound.
        result[order] = (max(Fraction(0),lam),max(Fraction(0),sig),xi)
    return result


def quadratic_maximum(a,b,radius):
    if a < 0 and not (b >= -2*a*radius):
        return (-b*b/(4*a)).upper()
    return max(arb(0),(radius*(a*radius+b)).upper())


def one_tilt_bound(axis,row,trial,center,norm,kappa,radius,amplitude,slope,order,prices):
    if len(prices)!=3 or prices[0]<0 or prices[1]<0:
        raise ValueError("Invalid balance or modal prices")
    lam,sig,xi=map(enclose,prices)
    ap = enclose(amplitude)
    box = (arb(2)/3).sqrt().upper()
    total = max(arb(0),((lam*(1+slope**2)-2*sig)*ap**2).upper())
    sqrt_norm = norm.sqrt()
    functions = (
        ((2/normalization(order))*axis**(order+1)-(lam/2)*axis**2*row,arb(1)),
        ((4*sig*ap/sqrt_norm)*axis*trial,arb(1)),
        ((2*ap*(xi-2*sig*center/sqrt_norm))*axis,1-kappa),
    )
    second_derivatives = []
    for poly,exp in functions:
        derivative=poly.derivative()
        second_derivatives.append(derivative.derivative()-4*exp*axis*derivative
                                  +(4*exp**2*axis**2-2*exp)*poly)

    def support(x):
        a,b0,b1=[p(x)*(-exp*x**2).exp() for p,exp in functions]
        return quadratic_maximum(a.upper(),abs(b0+b1).upper(),box)

    width=radius/PRICE_PANELS
    previous=support(arb(0))
    for j in range(PRICE_PANELS):
        upper=(j+1)*width
        x=(j*width).union(upper).nonnegative_part()
        current=support(upper)
        errors=[abs(p2(x)*(-exp*x**2).exp()).upper()*width**2/8
                for p2,(_,exp) in zip(second_derivatives,functions)]
        total+=((previous+current)/2+errors[0]*box**2+(errors[1]+errors[2])*box)*width
        previous=current
    # In the exterior, drop the negative row penalty. The trial has
    # unit row norm, so its exterior absolute moment is at most sqrt(row mass).
    kappa_gap=1-kappa
    row_mass = ((kappa_gap*radius**2).gamma_upper(arb(1)/2)
                /(kappa_gap.sqrt()*30*kappa.sqrt().upper()))
    mass = (radius**2).gamma_upper(arb(order+2)/2,1)
    balance_mass = (-kappa_gap*radius**2).exp()/kappa_gap
    return min((arb(2)/3).upper(),
               (total+box**2*mass+ap*box*(2*sig*row_mass.sqrt()
                                       +abs(xi)*balance_mass)).upper())


def initialise(band, priced_bounds):
    # The pinned CC10 callables are rebuilt from their source by existing
    # checkers. These scoped bindings expose the hybrid integrals and prices.
    with patch.object(central,"local_stage",full_stage), \
         patch.object(central,"raw_trial_tail",raw_trial_tail,create=True), \
         patch.object(central,"weight_ratio_cap",weight_ratio_cap,create=True), \
         patch.object(central,"priced_bounds",priced_bounds,create=True), \
         patch.object(conditional,"central_gain",full_gain), \
         patch.object(conditional,"mean_ratio_domain",mean_ratio_domain,create=True), \
         patch.object(shifted,"initialize",full_shift_initialize):
        cc10.initialize(band)
    cc10.proof.shifted.quad = FullRowQuadrature(
        cc10.RADIAL_PANELS,SCALED_RADIUS,2*band.mode_order)


def certify_slab(left,right,declared_prices=None):
    if not Fraction(7,10)<=left<=right<=Fraction(9,10):
        raise ValueError("Expected a slab inside [7/10,9/10]")
    ctx.prec = cc10.PRECISION
    row_tail_checks()
    rho=enclose(left).union(enclose(right))
    first_gain=cc10.INITIAL_GAIN
    gains={k:Fraction(0) for k in TILTS}
    if not rho*SCALED_RADIUS>=2:
        raise ValueError("The exterior row radius must lie in the polynomial-tail range")

    def parts(r,angular,row_order,gain):
        d,k,beta,tilt,row,modes,tail=cubic.mixed_parts(r,left,right,angular,row_order,gain,Fraction(0))
        for order,coef in gains.items():
            low,high=(enclose(rate)*enclose(coef)/(2*arb.pi()) for rate in (left,right))
            z=normalization(order)
            row[order-1]+=2*low/z
            modes[order]+=high/z**2
        return d,k,beta,tilt,row,modes,tail

    def priced_bounds(row,coefficients,center,norm,kappa,radius,amplitude,slope):
        if declared_prices is not None:
            proposal={order:tuple(map(Fraction,declared_prices[len(stages)][str(order)]))
                      for order in TILTS}
        else:
            proposal=propose_prices(row,coefficients,center,norm,kappa,amplitude,slope)
        axis=arb_poly([arb(0),arb(1)])
        pol,trial=map(arb_poly,(row,coefficients))
        values={order:one_tilt_bound(axis,pol,trial,center,norm,kappa,radius,
                                     amplitude,slope,order,proposal[order])
                for order in TILTS}
        return values,{str(order):list(map(str,proposal[order])) for order in TILTS}

    stages=[]
    with patch.object(cc10.proof.spent,"parts",parts):
        initialise(cubic.BAND,priced_bounds)
    for step in range(cc10.MAX_STAGES):
        stage=cc10.proof.shifted.checker(
            rho,first_gain,cc10.proof.shifted.quad,cc10.proof.shifted.angular,
            cubic.ROWS,cubic.BAND.clip_panels,cubic.BAND.raw_panels,enclose(cc10.NORM_CAP))
        if stage is None:
            raise ValueError((str(left),str(right),step,"profile bounds inconclusive"))
        if stage["status"]=="negative":
            if not arb(stage["total_upper"]) < enclose(cc10.NORM_CAP):
                raise ValueError("Insufficient centered norm enclosure")
            if declared_prices is not None and len(declared_prices)!=len(stages):
                raise ValueError("Unexpected extra price records")
            return dict(rho=list(map(str,(left,right))),stages=stages,
                        first_gain=str(first_gain),gains={str(k):str(v) for k,v in gains.items()},
                        total_upper=stage["total_upper"])
        if stage["status"]!="improved":
            raise ValueError("Unexpected conditional stage status")
        bounds,prices=stage["priced_bounds"]
        proposed={order:gain_scale(rho,order)*(arb(2)/3-bounds[order]) for order in TILTS}
        nxt={order:max(gains[order],cubic.rounded_gain(proposed[order])) for order in TILTS}
        new_first=max(first_gain,cubic.rounded_gain(stage["gain_lower"]))
        if new_first==first_gain and nxt==gains:
            raise ValueError((str(left),str(right),step,"conditional gains stalled"))
        for old,new,lim in [(first_gain,new_first,stage["gain_lower"])]+[
                (gains[order],nxt[order],proposed[order]) for order in TILTS]:
            if new>old and not enclose(new)<=lim:
                raise ValueError("A rounded increase exceeds its directed lower bound")
        stages.append(dict(first_gain=str(first_gain),gains={str(k):str(v) for k,v in gains.items()},
                           amplitude_bound=stage["amplitude_bound"],
                           squared_ratio_upper=stage["squared_ratio_upper"],prices=prices,
                           raw_upper={str(k):str(v) for k,v in bounds.items()}))
        first_gain,gains=new_first,nxt
    raise ValueError((str(left),str(right),"conditional stage limit"))


def replay_one(record):
    left,right=map(Fraction,record["rho"])
    check=certify_slab(left,right,[stage["prices"] for stage in record["stages"]])
    if check!=record:
        raise ValueError("The directed slab replay differs from the retained receipt")
    return check


def coverage(slabs):
    intervals=sorted(tuple(map(Fraction, slab["rho"])) for slab in slabs)
    merged=[]
    for left,right in intervals:
        if not merged or merged[-1][1]<left:
            merged.append((left,right))
        else:
            merged[-1]=(merged[-1][0],max(right,merged[-1][1]))
    return [list(map(str,edge)) for edge in merged]


def verify(record,workers):
    if record["coverage"]!=coverage(record["slabs"]):
        raise ValueError("The recorded slabs do not cover the declared intervals")
    if record["source_sha256"]!=pins():
        raise ValueError("Pinned proof inputs changed")
    if not record["slabs"]:
        raise ValueError("An empty receipt certifies no correlation")
    if workers==1:
        checks=list(map(replay_one,record["slabs"]))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            checks=list(pool.map(replay_one,record["slabs"]))
    return dict(intervals=coverage(checks),slabs=len(checks),
                max_norm=max(s["total_upper"] for s in checks))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    action=parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--slab",nargs=2,type=Fraction,metavar=("LEFT","RIGHT"))
    action.add_argument("--verify",nargs="?",const=RECEIPT,type=Path)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    if args.workers<1:
        parser.error("Choose at least one worker")
    if args.verify:
        if args.verify.suffix==".xz":
            with lzma.open(args.verify, "rt", encoding="utf-8") as handle:
                record=json.load(handle)
        else:
            record=json.loads(args.verify.read_text(encoding="utf-8"))
        print(verify(record,args.workers))
    else:
        slabs=[certify_slab(*args.slab)]
        print(json.dumps(dict(source_sha256=pins(),coverage=coverage(slabs),slabs=slabs),
                         indent=2))


if __name__=="__main__":
    main()
