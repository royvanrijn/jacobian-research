"""Directed raw-conditional optimality at the actual .786 stage 150."""

from concurrent.futures import ProcessPoolExecutor
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb,ctx
import check_three_cell_stage112_shaped_terminal as previous
import check_three_cell_joint_shaped_additive_extraction as angular
import three_cell_stage112_tilt2_modulus as tilt

RATE,RESERVE=Q(393,500),Q(1,4000)
SCOPE=(str(RATE),str(RESERVE),150,"37/500")
RECEIPT=Path(__file__).with_name("three_cell_stage150_raw_conditional_terminal_verification.json.xz")

def proof_pins():
    paths=(Path(__file__),Path(previous.__file__),Path(tilt.__file__),
           Path(angular.__file__),angular.RECEIPT)
    return {path.name:sha256(path.read_bytes()).hexdigest() for path in paths}

def correction(stage):
    tilt.verify_ap_cap()
    modulus,_,_,margin=tilt.verify(stage,arb(3))
    if not (modulus<arb(9)/10 and margin>arb(997)/1000):
        raise ValueError("The fixed second-tilt allowance failed")
    return (previous.exact(RATE)**2*(arb(9)/10)/(32*arb.pi()**2)).upper()

from check_three_cell_signed_spectral_sine_support import square_enclosure as sq

def exact(x):
    return previous.exact(Q(x))

def replay_bin(job):
    stage,box=job
    ctx.prec=128
    compiler=previous.flat.base.rescale
    validate=compiler(previous.validate_shape,"<stage150 directed raw-conditional shape floor>",{
        "floor=arb(6)":"floor=arb(61)/10",
    })
    terminal_check=compiler(previous.replay,"<stage150 directed raw-conditional low comparison>",{
        "    total_cost=RAW+C*raw.upper()*TARGET**2":
        "    if not raw<exact('41/25'):\n        raise ValueError('The raw first tilted modulus exceeds its certified bin range')\n    total_cost=RAW+C*BIN_UPPER*TARGET**2+PRICE",
        "    assert U<charge,(U,charge)":
        "    charge+=rate*PRICE*(BIN_LOWER if PRICE>=0 else BIN_UPPER)/(2*PI)\n    if not U<charge:\n        raise ValueError(('raw-bin comparison missed',U,charge))\n    return (U.upper(),charge.lower(),(charge-U).lower())",
    })
    F1=Q(278561,100000)
    RAW=previous.exact(F1)+11*previous.theta/4+2*(1-previous.theta)+27*previous.xi/16
    MEAN=previous.exact(F1)+5*previous.theta/4+2*(1-previous.theta)-27*previous.xi/16
    validate.__globals__.update(C=arb(1143)/50,MEAN=MEAN)
    lo,hi,p=map(exact,box)
    terminal_check.__globals__.update(F1=F1,RAW=RAW,C=arb(1143)/50,
        TARGET=arb(37)/500,DELTA=arb(897)/1000,validate_shape=validate,
        shared_slack_charge=correction,exact=exact,BIN_LOWER=lo,BIN_UPPER=hi,PRICE=p)
    with patch.object(previous.signed,"RESERVE",RESERVE):
        result=terminal_check(stage)
    print("Fixed stage150 raw bin",box,result,flush=True)
    return [box,list(map(str,result))]

def matched_replay(stage=None,workers=4):
    if workers<1:
        raise ValueError("Choose at least one directed worker")
    tape=json.loads(lzma.decompress(RECEIPT.read_bytes()))
    if tuple(tape["scope"])!=SCOPE or tape["source_sha256"]!=proof_pins():
        raise ValueError("Changed exact stage-150 proof scope")
    if stage is not None and stage!=tape["stage"]:
        raise ValueError("Changed exact stage150 raw-conditional comparison")
    stage=tape["stage"]
    boxes=tape["boxes"]
    bounds=[tuple(map(Q,b[:2])) for b in boxes]
    if bounds[0][0]!=0 or bounds[-1][1]!=Q(41,25) or any(
            x>=y or (i>0 and x!=bounds[i-1][1]) for i,(x,y) in enumerate(bounds)):
        raise ValueError("The fixed raw bins do not cover the allowed range")
    ctx.prec=128
    with ProcessPoolExecutor(max_workers=workers) as pool:
        results=list(pool.map(replay_bin,((stage,box) for box in boxes)))
    margin=min(arb(row[1][2]).lower() for row in results)
    print("Complete directed conditional raw comparison",len(results),margin,flush=True)
    return margin

if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=4)
    args=p.parse_args()
    matched_replay(workers=args.workers)
