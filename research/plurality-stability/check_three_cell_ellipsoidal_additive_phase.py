"""Directed phase comparison with a continuous first gain and additive positive slack."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch
import json
import sys

from flint import arb

import check_three_cell_additive_positive_extraction as positive
import check_three_cell_ellipsoidal_priced_phase as proof

INTERIOR_ROWS = positive.INTERIOR_ROWS
base = proof.base
MOMENTS = Path(__file__).with_name("three_cell_additive_phase_moments.json")
RECEIPT = Path(__file__).with_name("three_cell_ellipsoidal_additive_phase_verification.json.xz")

CLAIMS = (
    (".121", ".091", "2.23"),
    (".146", ".104", "2.08"),
    (".151", ".109", "2.04"),
    (".125", ".096", "2.20"),
    (".114", ".091", "2.25"),
    (".163", ".114", "1.96"),
    (".132", ".096", "2.17"),
    (".140", ".103", "2.11"),
    (".257", ".147", "1.235"),
    (".263", ".149", "1.18"),
    (".269", ".153", "1.13"),
    (".230", ".140", "1.45"),
    (".215", ".137", "1.56"),
    (".085", ".073", "2.37"),
    (".103", ".084", "2.31"),
    (".111", ".088", "2.28"),
    (".090", ".075", "2.36"),
    (".077", ".071", "2.39"),
)


ORIGINAL_FIRST = proof.coupled.coupled_first_gain

def parabolic_gain(stage):
    raw=arb(stage["mu_raw_profile_upper"]).upper()
    mean=arb(stage["mu_mean_upper"]).upper()
    cut=arb(7)/100
    prev=ORIGINAL_FIRST(stage)
    if raw<=cut:
        return prev
    low_stage=dict(stage)
    low_stage["mu_raw_profile_upper"]=proof.base.central.upper_float(cut)
    below=ORIGINAL_FIRST(low_stage)
    sqrt6=arb(6).sqrt()
    def supports(q):
        curvature=q-Fraction(19,36)
        for R in [cut,raw]:
            linear=32*R/(3*sqrt6)
            constant=arb(9)/4-16*(arb(2)/3-R)**2/3-16*R**2/6-(arb(11)/4+proof.base.enclose(q))*R
            c=proof.base.enclose(curvature)
            if not (constant>=0 and constant-linear*mean+c*mean**2>=0):
                return False
            if curvature>0 and not (2*c*mean<=linear):
                if not constant-linear**2/(4*c)>=0:
                    return False
        return True
    lower=Fraction(0)
    upper=Fraction(10,3)
    for _ in range(22):
        mid=(lower+upper)/2
        if proof.base.enclose(mid)<=below and supports(mid):
            lower=mid
        else:
            upper=mid
    return max(prev,proof.base.enclose(lower).lower())

extracted = proof.base.rescale(proof.first_gain, "<extracted positive budget>", {
    "return max(exact.first_gain_bound(stage), extracted)": "return extracted",
})
repricing = proof.base.rescale(proof.certify_slab, "<additive tilted budget method>", {
    "    state = {}": "    state = {'ap_active':False, 'first':arb(0)}",
    "    def quartic(degree, raw):": (
        "    def first_bound(stage):\n"
        "        state['first'] = extracted(stage)\n"
        "        if state['ap_active']:\n"
        "            return state['first']\n"
        "        return max(exact.first_gain_bound(stage), state['first'])\n"
        "\n"
        "    def quartic(degree, raw):"
    ),
    "    def even(bounds, raw_first, rho):": (
        "    def even(bounds, raw_first, rho, new_first):"
    ),
    "            gains[degree] = 4*frequency*(arb.pi()*s.sqrt()).sin()**2/s\n        return gains": (
        "            gains[degree] = 4*frequency*(arb.pi()*s.sqrt()).sin()**2/s\n"
        "            if degree==2 and (state['ap_active'] or base.enclose(new_first)<=state['first']):\n"
        "                extra=ap_variance(upper)\n"
        "                if extra>0:\n"
        "                    gains[degree] += 12*rho*extra/(5*arb.pi())\n"
        "                    state['ap_active']=True\n"
        "        return gains"
    ),
    "    })\n    certify.__globals__.update": (
        "        \"        propose_even=even_gains_bound(bounds,stage['mu_raw_profile_upper'],rho)\":\n"
        "            \"        propose_even=even_gains_bound(bounds,stage['mu_raw_profile_upper'],rho,new_first)\",\n"
        "    })\n    certify.__globals__.update"
    ),
    "patch.object(coupled.modal, \"first_gain\", first_gain)": (
        "patch.object(coupled.modal, \"first_gain\", first_bound)"
    ),
    "    result[\"joint_tilted_means\"] = use_tilt_means": (
        "    result[\"joint_tilted_means\"] = use_tilt_means\n"
        "    result['ap_active'] = state['ap_active']"
    ),
})

def ap_variance(raw):
    gain = arb(0)
    for minimum, coefficient in INTERIOR_ROWS:
        cutoff = Fraction(3,2)*(Fraction(1,3)-2*minimum)**2
        q = (proof.base.enclose(coefficient)*(1-raw/proof.base.enclose(cutoff))/4).lower()
        gain = max(gain,q)
    return gain

repricing.__globals__.update(extracted=extracted, ap_variance=ap_variance)

def certify_slab(left, right, declared_stages=None, declared_fields=None, *,
                 use_tilt_means=True):
    with (
        patch.object(proof.mixed, "CLAIMS", proof.mixed.CLAIMS+CLAIMS),
        patch.object(proof.coupled, "coupled_first_gain", parabolic_gain),
    ):
        return repricing(left, right, declared_stages, declared_fields,
                         use_tilt_means=use_tilt_means)


def pins():
    paths = (Path(__file__), MOMENTS, Path(positive.__file__), positive.RECEIPT)
    return proof.pins() | {path.name: sha256(path.read_bytes()).hexdigest() for path in paths}


def replay_one(record):
    left,right=map(Fraction, record["rho"])
    check=certify_slab(left,right,record["stages"],record["ellipsoid_fields"],
                       use_tilt_means=record["joint_tilted_means"])
    if check!=record:
        raise ValueError("The additive phase comparison differs from the retained receipt")
    return check


verify=base.rescale(base.verify,"<additive phase verify>",{})
verify.__globals__.update(pins=pins,replay_one=replay_one)
rate_command=base.rescale(base.main,"<additive phase rate command>",{})
rate_command.__globals__.update(RECEIPT=RECEIPT,certify_slab=certify_slab,verify=verify,pins=pins)


def main():
    if len(sys.argv)>1 and sys.argv[1] in ("--write-moments","--verify-moments"):
        parser=ArgumentParser(description=__doc__)
        parser.add_argument("action",choices=("write","verify"))
        parser.add_argument("--workers",type=int,default=3)
        args=parser.parse_args([sys.argv[1][2:].split("-")[0],*sys.argv[2:]])
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            result=list(pool.map(proof.mixed.replay_claim,CLAIMS))
        if args.action=="write":
            MOMENTS.write_text(json.dumps(result,indent=2)+"\n")
        elif result!=json.loads(MOMENTS.read_text()):
            raise ValueError("The supplemental sine moment proof differs from the retained receipt")
        print(f"{len(result)} directed sine moment inequalities")
    else:
        rate_command()


if __name__=="__main__":
    main()
