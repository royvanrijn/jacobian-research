"""Replay the fixed full-branch stage-112 sine gain at rho 393/500."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb,ctx
import check_three_cell_stage100_directional_786 as previous

RATE=Q(393,500)
RESERVE=Q(1,4000)
GAIN=Q(171,50)
CUT=Q(1,20)
F1=Q(273001,100000)
DELTAS={Q(447,500)}
proof=previous.proof
ex=proof.exact
base=previous.base
signed=previous.signed
bindings=dict(GAIN=GAIN,CUT=CUT,F1=F1,DELTAS=DELTAS,settings=dict(GAIN=GAIN,CUT=CUT,F1=F1))
RECEIPT=Path(__file__).with_name("three_cell_stage112_directional_786_verification.json.xz")

def signed_chunk(job):
    with patch.multiple(previous,**bindings):
        return previous.signed_chunk(job)

def priced_chunk(job):
    with patch.multiple(previous,**bindings):
        return previous.priced_chunk(job)

def proof_pins():
    sources=(Path(__file__),previous.RECEIPT)
    return previous.proof_pins()|{path.name:sha256(path.read_bytes()).hexdigest() for path in sources}

def replay(tape,pool,workers):
    scope=(tape["rho"],tape["reserve"],tape["stage_index"],tape["gain"],tape["low_a"])
    if scope!=("393/500","1/4000",112,"171/50","1/20"):
        raise ValueError("Changed exact stage-112 scope")
    if tape["full_metric_low"]!={"price":"3","reserve":"1/4000","panels":1400,"bins":128}:
        raise ValueError("Changed low branch")
    state=tape["stage"]
    priced,analytic,blended=tape["cover"]["passed"],tape["cover"]["rejected"],tape["blend_cover"]
    if len(priced)!=74 or analytic or len(blended)<141:
        raise ValueError("Unexpected full-branch inputs")
    proof.check_cover_partition([[row[0], row[1]] for row in priced]+
                                [[row[1], row[2]] for row in blended],analytic)
    g=base.full_resolvent(ex(RATE),state,arb(3),reserve=ex(RESERVE),panels=1400)
    raw=base.verify_low_amplitude(state,ex(CUT),GAIN,*g[:3],bins=128)
    if not raw<ex(Q(4146,1000000)):
        raise ValueError("Changed low raw moment bound")
    pjobs=[(state,tape["witness"],part) for part in base.stage47.later.partition(priced,workers)]
    bjobs=[(state,part,list(map(proof.endpoints,g[:3])))
           for part in base.stage47.later.partition(blended,workers)]
    upper=max(map(proof.a_row,pool.map(priced_chunk,pjobs)))
    negative=max(map(proof.a_row,pool.map(signed_chunk,bjobs)))
    count=sum(Q(row[-2])>0 for row in blended)
    if not (upper<arb(9)/4 and negative<0):
        raise ValueError("Incomplete directed high-amplitude support")
    print("Fixed .786 stage 112 gain 171/50, low raw",raw.upper(),"inherited",upper.upper(),
          "blended",negative.upper(),len(priced),"priced,",len(blended),"directional,",
          count,"nonzero ellipse prices",flush=True)

def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--receipt",type=Path,default=RECEIPT)
    parser.add_argument("--workers",type=int,default=3)
    args=parser.parse_args()
    if args.workers<1:
        parser.error("Choose at least one support worker")
    tape=json.loads(lzma.decompress(args.receipt.read_bytes()))
    if tape["source_sha256"]!=proof_pins():
        raise ValueError("Changed stage-112 proof sources")
    ctx.prec=128
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        replay(tape["record"],pool,args.workers)

if __name__=="__main__":
    main()
