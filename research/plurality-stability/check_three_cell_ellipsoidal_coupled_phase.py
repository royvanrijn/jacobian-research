"""Directed comparison with joint sine and higher-phase minorants."""

import json
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

import check_three_cell_ellipsoidal_parabolic_first as parabolic
import check_three_cell_ellipsoidal_sine_moments as modal


from fractions import Fraction
from math import comb
from flint import arb

SLOPES = {
    3: (105, 108, 113, 122, 143, 184, 260),
    5: (104, 117, 145, 197, 290),
    7: (99, 116, 148, 205, 310),
    9: (96, 115, 150, 210, 320),
}
FACTORS={3:Fraction(1),5:Fraction(1),7:Fraction(963,1000),9:Fraction(187,200)}

def bounds():
    board={}
    n=8192
    for degree,slopes in SLOPES.items():
        harmonics=[(degree-2*j,arb(comb(degree,j))/(degree-2*j)**2)
                   for j in range((degree+1)//2)]
        weights=sum(b for _,b in harmonics)
        pi=arb.pi()
        lips=sum(b*(m*pi/2)**3 for m,b in harmonics)/weights
        converted=[arb(s)/100 for s in slopes]
        minima=[arb(0) for _ in slopes]
        for j in range(n):
            x=arb(2*j+1)/(2*n)
            z=(sum(b*(m*pi*x/2).sin()**2 for m,b in harmonics)/(weights*x**2))-1
            for i,b in enumerate(converted):
                a=z-b*(1-x**2)
                minima[i]=min(minima[i],(a-(lips+2*b)/(2*n)).lower())
        board[degree]=list(zip(converted,minima))
    return board

def qshape(raw,baseline):
    x=raw.upper()
    if not 0<=x<arb(1)/6:
        return baseline(raw)
    return max(baseline(raw),(arb(4)/3-2*(2*x/3).sqrt()-x).lower())

def gain(degree,q,minorants):
    factor=FACTORS[degree]
    v=(arb(factor.numerator)/factor.denominator*q).lower()
    return max(v,*((2*a+b*q).lower() for b,a in minorants[degree]))

def coupled_first_gain(stage):
    raw=arb(stage["mu_raw_profile_upper"]).upper()
    mean=arb(stage["mu_mean_upper"]).upper()
    pi=arb.pi()
    sine=arb(3).sqrt()/2
    b=pi/2
    lower=9*(sine-pi/6)
    upper=3*pi/2
    mass=6*(3*sine-2)
    projected=(lower+upper)/(2*arb(6).sqrt())+(upper-lower)/(2*arb(2).sqrt())
    d=b*b-arb(5)/4
    a=2*sine*mass-arb(11)/4
    beta=2*b*projected
    gamma=upper*upper/2
    if not (raw>mean**2 and a-d-gamma*mean**2-beta*mean >= 0):
        return arb(0)
    bottom,top=Fraction(0),Fraction(10,3)
    for _ in range(23):
        mid=(bottom+top)/2
        q=arb(mid.numerator)/mid.denominator
        curvature=q-d
        linear=beta*raw
        constant=(a-gamma*raw-q)*raw
        bracket=min(constant.lower(),(constant-linear*mean+curvature*mean**2).lower())
        if curvature>0 and (linear/(2*curvature)).lower()<=mean:
            bracket=min(bracket,(constant-linear**2/(4*curvature)).lower())
        elif not (curvature>0 or curvature<=0):
            bracket=(constant-linear*mean+min(arb(0),curvature.lower())*mean**2).lower()
        if bracket>=0:
            bottom=mid
        else:
            top=mid
    return (arb(bottom.numerator)/bottom.denominator).lower()

# Extra conditional inequalities are verified by the same normalized
# moment cover. The replay checks every declared cap before using it.
EXTRA = (
    ("147/1000", "99/1000", "37/20"),
    ("1/8", "23/250", "191/100"),
    ("14/125", "43/500", "199/100"),
)

REFINED = (
    ("33/100", "79/500", "101/100"),
    ("287/1000", "147/1000", "107/100"),
    ("141/500", "18/125", "11/10"),
    ("57/250", "127/1000", "147/100"),
    ("51/250", "59/500", "31/20"),
    ("23/125", "14/125", "17/10"),
    ("159/1000", "53/500", "7/4"),
    ("149/1000", "21/200", "46/25"),
    ("131/1000", "97/1000", "189/100"),
)

base=modal.base
exact=parabolic.joint.exact
phase=exact.shifted
RECEIPT=Path(__file__).with_name("three_cell_ellipsoidal_coupled_phase_verification.json.xz")
MOMENT_RECEIPT=Path(__file__).with_name("three_cell_ellipsoidal_coupled_phase_moments.json")
FIRST_GAIN=modal.first_gain
QUARTIC=phase.quartic_ratio


def certify_slab(left,right,declared_stages=None,declared_fields=None,*,refined=False):
    claims=(*EXTRA,*REFINED) if refined else EXTRA
    base.ctx.prec=base.cc10.PRECISION
    minorants=bounds()

    def tilted_quartic(raw):
        return qshape(raw,QUARTIC)

    def odd(order,raw):
        return gain(order,tilted_quartic(raw),minorants)

    def first_gain(stage):
        old=FIRST_GAIN(stage)
        raw=arb(stage["mu_raw_profile_upper"]).upper()
        mean=arb(stage["mu_mean_upper"]).upper()
        best=max(old,coupled_first_gain(stage))
        for raw_cap,mean_cap,coefficient in claims:
            if raw<=base.enclose(Fraction(raw_cap)) and mean<=base.enclose(Fraction(mean_cap)):
                best=max(best,base.enclose(Fraction(coefficient)).lower())
        return best

    certify=base.rescale(exact.CERTIFY,"<coupled higher phase comparison>",{
        "quartic_ratio(bounds[order])*enclose(ODD_FACTORS[order])":"odd(order,bounds[order])",
    })
    certify.__globals__["odd"]=odd
    with (
        patch.object(exact,"CERTIFY",certify),
        patch.object(phase,"quartic_ratio",tilted_quartic),
        patch.object(modal,"first_gain",first_gain),
    ):
        result=modal.certify_slab(left,right,declared_stages,declared_fields)
    if refined:
        result["refined_moment_caps"]=True
    return result


def pins():
    paths=(Path(__file__),MOMENT_RECEIPT)
    return modal.pins() | {path.name:sha256(path.read_bytes()).hexdigest() for path in paths}


def replay_one(record):
    left,right=map(Fraction,record["rho"])
    check=certify_slab(left,right,record["stages"],record["ellipsoid_fields"],
                       refined=record.get("refined_moment_caps",False))
    if check!=record:
        raise ValueError("The coupled higher-phase slab differs from the retained receipt")
    return check


verify=base.rescale(base.verify,"<coupled higher phase verify>",{})
verify.__globals__.update(pins=pins,replay_one=replay_one)
main=base.rescale(base.main,"<coupled higher phase command>",{})
main.__globals__.update(RECEIPT=RECEIPT,certify_slab=certify_slab,verify=verify,pins=pins)

def moment_receipt(write=False):
    with ProcessPoolExecutor(max_workers=3) as pool:
        records = list(pool.map(modal.moments.replay_claim, (*EXTRA,*REFINED)))
    if write:
        MOMENT_RECEIPT.write_text(json.dumps(records, indent=2)+"\n")
    elif records != json.loads(MOMENT_RECEIPT.read_text()):
        raise ValueError("The coupled-phase sine moments differ from the retained receipt")
    return records


def command():
    import sys

    if sys.argv[1:] in (["--verify-moments"], ["--write-moments"]):
        print(json.dumps(moment_receipt(sys.argv[1]=="--write-moments")))
    else:
        main()


if __name__=="__main__":
    command()
