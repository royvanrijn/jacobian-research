"""Directed three-cell comparison with capped weighted odd moments."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
import json
import lzma
from math import comb, factorial
from pathlib import Path

from flint import arb

import check_three_cell_cubic_tilt_comparison as cubic


cc10, central, anchor = cubic.cc10, cubic.central, cubic.anchor
enclose = anchor.enclose
TILTS = (3, 5, 7, 9)
MODAL_TILTS = (3,)
START = cubic.DOMAIN[1]
RECEIPT = Path(__file__).with_name(
    "three_cell_weighted_tilt_comparison_verification.json.xz"
)


def normalization(order):
    return ((arb(order) + 2)/2).gamma()


def gain_scale(rho, order):
    """Coefficient of the odd quartic reserve after radial integration."""
    angular = sum(Fraction(comb(order,j), (order-2*j)**2)
                  for j in range((order+1)//2))
    gam = normalization(order)
    return 4*rho**(order-1)*gam**2*enclose(angular)/(arb.pi()*factorial(order))


def lower_coefficients(row):
    return tuple(c.nonnegative_part().lower() for c in row)


def choose_multiplier(energy, row, order):
    """Propose a rational multiplier and a point inside its support."""
    import numpy as np
    from scipy.optimize import minimize_scalar
    from scipy.special import gamma

    x = np.arange(1,8001,dtype=float)*.001
    pdf = 2*x**(order+1)*np.exp(-x*x)/gamma(1+order/2)
    density = np.polynomial.polynomial.polyval(x,[float(c) for c in row])*x*x*np.exp(-x*x)/2
    energy = float(energy)
    def score(lam):
        return lam*energy + 2/3000*np.maximum(pdf-lam*density,0).sum()

    ratio = pdf/density
    optimum = minimize_scalar(score,bounds=(0,float(ratio.max())+1),method="bounded")
    peak_index = np.argmax(ratio)
    return Fraction(round(optimum.x*2**20),2**20), Fraction(int(peak_index)+1,1000)


def gamma_mass(lo, hi, power, regularized=False):
    a=arb(power)/2
    return ((enclose(hi)**2).gamma_lower(a,int(regularized))
            -(enclose(lo)**2).gamma_lower(a,int(regularized)))


def budget_bound(energy, row, order, lam, peak):
    """Enclose the positive part using its single-interval support."""
    if lam < 0 or not 0 < peak < 16:
        raise ValueError("Invalid weighted-moment witness")
    norm = normalization(order)
    cap = arb(2)/3
    if lam == 0:
        return cap.upper()

    weights = [enclose(lam)*c for c in row]
    def positive(y):
        x = enclose(y)
        return 4*x**(order-1)/norm-cubic.central.poly(weights,x)

    if not positive(peak) > 0 or not positive(Fraction(16)) < 0:
        return cap.upper()
    left0,left1 = Fraction(0),peak
    right0,right1 = peak,Fraction(16)
    for _ in range(24):
        mid = (left0+left1)/2
        value = positive(mid)
        if value > 0:
            left1 = mid
        elif value < 0:
            left0 = mid
        else:
            break
    for _ in range(24):
        mid = (right0+right1)/2
        value = positive(mid)
        if value > 0:
            right0 = mid
        elif value < 0:
            right1 = mid
        else:
            break

    measured = gamma_mass(left0,right1,order+2,True)
    row_mass = sum((c/4)*gamma_mass(left1,right0,k+3) for k,c in enumerate(row))
    return min(cap.upper(),(enclose(lam)*energy+cap*(measured-enclose(lam)*row_mass)).upper())

def density_cap(row,order):
    coeffs=lower_coefficients(row)
    power=order-1
    def derivative(x):
        y=enclose(x)
        return sum((k-power)*a*y**(k-power) for k,a in enumerate(coeffs))
    lo,hi=Fraction(1,10),Fraction(10)
    if not derivative(lo)<0<derivative(hi):
        raise ValueError("No density ratio bracket")
    for _ in range(32):
        mid=(lo+hi)/2
        value=derivative(mid)
        if value>0:
            hi=mid
        elif value<0:
            lo=mid
        else:
            break
    floor=sum(a*enclose(lo if k>=power else hi)**(k-power)
              for k,a in enumerate(coeffs))
    return (4/(normalization(order)*floor)).upper()


def stage_hook(original):
    from flint import arb_poly
    def weighted(rho,d,kappa,beta,tilt,row,modes,ww,uu,tt,image,norm,roots,residual,delta,excess,slope,
                 vec,clip_panels,raw_panels,angle_bins,use_shift):
        args=(rho,d,kappa,beta,tilt,row,modes,ww,uu,tt,image,norm,roots,residual,delta,excess,slope,
              vec,clip_panels,raw_panels,angle_bins,use_shift)
        result=original(*args)
        if result is None:
            return None
        gammas={k:normalization(k) for k in MODAL_TILTS}
        cap={k:density_cap(row,k) for k in MODAL_TILTS}
        multipliers={k:[(cap[k]*enclose(f)).upper() for f in map(Fraction,
                     ("17/16","9/8","5/4","3/2","2","3"))] for k in MODAL_TILTS}
        coeff=[roots[k]*vec[k,0] for k in range(len(modes))]
        center=sum(a*b for a,b in zip(coeff,uu))/ww
        kernel=arb_poly(coeff)
        denominator=arb_poly(row)
        raw={k:arb(0) for k in MODAL_TILTS}
        resolvent={k:[arb(0) for lam in multipliers[k]] for k in MODAL_TILTS}
        radius=6
        blocks=2400
        dx=arb(radius)/blocks
        scale=32/norm
        for i in range(blocks):
            x=(i*dx).union((i+1)*dx)
            q=denominator(x)
            assert q>0
            common=scale*(-(1-2*kappa)*x*x).exp()*((-kappa*x*x).exp()*kernel(x)-center)**2/q**2*dx
            for k in MODAL_TILTS:
                factor=x**(k-1)/gammas[k]
                value=common*factor
                weight=min(cap[k],(4*factor/q).upper())
                raw[k]+=value
                for j,lam in enumerate(multipliers[k]):
                    resolvent[k][j]+=value/(lam-weight)
        A=enclose(Fraction(result["amplitude_bound"]))
        H2=enclose(Fraction(result["squared_ratio_upper"]))
        proof_by_tilt={}
        for k in MODAL_TILTS:
            tail=min((4/(gammas[k]*a*arb(radius)**(i-k+1))).upper()
                     for i,a in enumerate(row) if i>=k)
            M=min(cap[k],(raw[k]+tail).upper())
            estimate=cap[k]*(1+H2)
            if M<cap[k]/(1+H2):
                estimate=min(estimate.upper(),(M.sqrt()+(H2*(cap[k]-M)).sqrt())**2)
            for lam,upper_integral in zip(multipliers[k],resolvent[k]):
                estimate=min(estimate.upper(),(lam*(1+H2)-lam/(1+upper_integral+tail/(lam-tail))).upper())
            proof_by_tilt[k]=(A**2*estimate).upper()
        result["modal_raw"]=proof_by_tilt
        return result
    return weighted


def certify_slab(left, right, modal=False, witnesses=None):
    if not START <= left <= right or 2*right**2 >= 1:
        raise ValueError("Wrong correlation domain for the exponential row projection")
    cubic.ctx.prec = cc10.PRECISION
    rho = enclose(left).union(enclose(right))
    first_gain = cc10.INITIAL_GAIN
    gains = {k:Fraction(0) for k in TILTS}
    stages = []

    def current_parts(rate, angular, row_order, gain):
        d,k,beta,tilt,row,modes,tail = cubic.mixed_parts(
            rate,left,right,angular,row_order,gain,Fraction(0)
        )
        for order,coefficient in gains.items():
            low,high = (enclose(endpoint)*enclose(coefficient)/(2*arb.pi())
                        for endpoint in (left,right))
            norm = normalization(order)
            row[order-1] += 2*low/norm
            modes[order] += high/norm**2
        return d,k,beta,tilt,row,modes,tail

    original_parts, original_stage = cc10.proof.spent.parts, central.local_stage
    cc10.proof.spent.parts = current_parts
    central.local_stage = cubic.scaled_stage
    try:
        cc10.initialize(cubic.BAND)
        cc10.proof.shifted.quad = cubic.ScaledQuadrature(
            cc10.RADIAL_PANELS,cubic.SCALED_RADIUS,2*cubic.BAND.mode_order
        )
    finally:
        cc10.proof.spent.parts,central.local_stage = original_parts,original_stage

    checker = cc10.proof.shifted.checker
    if modal:
        namespace = checker.__globals__
        namespace["local_stage"] = stage_hook(namespace["local_stage"])
    rho_scope = [str(left),str(right)]
    for index in range(cc10.MAX_STAGES):
        stage = checker(
            rho,first_gain,cc10.proof.shifted.quad,cc10.proof.shifted.angular,
            cubic.ROWS,cubic.BAND.clip_panels,cubic.BAND.raw_panels,enclose(cc10.NORM_CAP),
        )
        if stage is None:
            raise ValueError((rho_scope,index,"inconclusive profile bounds"))
        if stage["status"] == "negative":
            if not arb(stage["total_upper"]) < enclose(cc10.NORM_CAP):
                raise ValueError((rho_scope,index,"terminal norm too large"))
            if witnesses is not None and index != len(witnesses):
                raise ValueError("Unused witnesses after terminal comparison")
            return dict(rho=rho_scope,modal=modal,stages=stages,first_gain=str(first_gain),
                        gains={str(k):str(v) for k,v in gains.items()},
                        total_upper=stage["total_upper"])

        if stage["status"] != "improved":
            raise ValueError((rho_scope,index,"unexpected stage"))
        if witnesses is not None and index >= len(witnesses):
            raise ValueError("Missing weighted-moment witnesses")
        _,_,_,_,row,_,_ = current_parts(
            rho,cc10.proof.shifted.angular,cubic.ROWS,first_gain
        )
        energy = (enclose(Fraction(stage["amplitude_bound"]))**2
                  *(1+enclose(Fraction(stage["squared_ratio_upper"])))).upper()
        lower_row = lower_coefficients(row)
        updated = {}
        selected = {}
        for order in TILTS:
            if witnesses is None:
                lam,peak = choose_multiplier(energy,lower_row,order)
            else:
                lam,peak = map(Fraction,witnesses[index]["multipliers"][str(order)])
            upper = budget_bound(energy,lower_row,order,lam,peak)
            if modal and order in MODAL_TILTS:
                upper = min(upper,stage["modal_raw"][order])
            allowed = gain_scale(rho,order)*(arb(2)/3-upper)
            quantized = cubic.rounded_gain(allowed)
            updated[order] = max(gains[order],quantized)
            if updated[order] > gains[order] and not enclose(updated[order]) <= allowed:
                raise ValueError("Rounded weighted gain exceeds the directed lower reserve")
            selected[str(order)] = [str(lam),str(peak),str(upper),str(quantized)]

        first_update = max(first_gain,cubic.rounded_gain(stage["gain_lower"]))
        if first_update > first_gain and not enclose(first_update) <= stage["gain_lower"]:
            raise ValueError("Rounded first gain exceeds the directed lower reserve")
        if first_update == first_gain and updated == gains:
            raise ValueError((rho_scope,index,"weighted gain stalled"))
        stages.append(dict(
            first_gain=str(first_gain), first_update=str(first_update),
            gains={str(k):str(v) for k,v in gains.items()},
            updates={str(k):str(v) for k,v in updated.items()},
            energy=str(energy), moment=selected,
        ))
        first_gain,gains = first_update,updated
    raise ValueError((rho_scope,"weighted stage limit"))


def replay(record):
    left,right = map(Fraction,record["rho"])
    witnesses = [
        {"multipliers": {str(k):stage["moment"][str(k)][:2] for k in TILTS}}
        for stage in record["stages"]
    ]
    checked = certify_slab(left,right,record["modal"],witnesses)
    if record != checked:
        raise ValueError(f"Directed replay differs from retained data on {left},{right}")
    return checked["total_upper"]


def pins():
    paths = (Path(cubic.__file__),cubic.RECEIPT)
    return cubic.pins() | {path.name:sha256(path.read_bytes()).hexdigest() for path in paths}


def parameters():
    return cubic.parameters() | {
        "tilts": list(TILTS),
        "modal_tilts": list(MODAL_TILTS),
        "moment_root_steps": 24,
        "modal_panels": 2400,
        "modal_radius": 6,
    }


def verify(record, workers):
    if record["source_sha256"] != pins() or record["parameters"] != parameters():
        raise ValueError("Pinned cubic certificate sources differ")
    slabs = record["slabs"]
    bounds = [tuple(map(Fraction,slab["rho"])) for slab in slabs]
    if (not bounds or bounds[0][0] != START
            or list(map(str,(START,bounds[-1][1]))) != record["cover"]
            or any(a >= b for a,b in bounds)
            or any(a[1] != b[0] for a,b in zip(bounds,bounds[1:]))):
        raise ValueError("Slabs must form the complete adjoining cover")
    points = record["points"]
    if any((ab:=tuple(map(Fraction,p["rho"])))[0] != ab[1] for p in points):
        raise ValueError("Isolated point receipts must have equal endpoints")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        norms = list(pool.map(replay,slabs+points))
    return dict(cover=record["cover"],slabs=len(slabs),maximum_norm=max(norms[:len(slabs)]),
                points={p["rho"][0]:n for p,n in zip(points,norms[len(slabs):])})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--verify", nargs="?", const=RECEIPT, type=Path)
    action.add_argument("--slab", nargs=2, type=Fraction)
    parser.add_argument("--modal", action="store_true")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Choose at least one worker")
    if args.verify:
        with lzma.open(args.verify, "rt", encoding="utf-8") as file:
            print(verify(json.load(file),args.workers))
    else:
        print(json.dumps(certify_slab(*args.slab,args.modal),indent=2))


if __name__ == "__main__":
    main()
