"""Replay the actual q339/100 stage66 gain by clipping a strict stronger cover."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb,ctx
import check_three_cell_stage58_directional_788 as previous
from three_cell_sine_full_resolvent import full_resolvent

earlier,predecessor=previous.earlier,previous.predecessor
P,ex=previous.P,previous.ex
base,ellipse=previous.base,previous.ellipse
signed=base.signed
RATE,RESERVE=previous.RATE,previous.RESERVE
GAIN,CUT=Q(339,100),Q(339,5000)
STAGES=(*previous.STAGES,66)
GAINS=(*previous.GAINS,GAIN)
RECEIPT=Path(__file__).with_name("three_cell_stage66_directional_788_verification.json.xz")
MONOMIAL_GAIN=earlier.SQRT3_LOSS
SET={"RATE":RATE,"RESERVE":RESERVE,"GAIN":GAIN,"CUT":CUT,
     "F1":Q(259911,100000),"FLOOR":Q(947,1000),"DELTA":Q(87,100)}

def proof_pins():
    sources=(Path(__file__),previous.RECEIPT,Path(ellipse.__file__),
             Path(full_resolvent.__code__.co_filename))
    return previous.proof_pins() | {path.name:sha256(path.read_bytes()).hexdigest() for path in sources}

def replay(state,tape,pool,workers):
    if (tape["scope"]!=[str(RATE),str(RESERVE),66,str(GAIN)] or tape["stage"]!=state
            or {k:Q(v) for k,v in tape["constants"].items()}!=SET
            or Q(tape["low_cut"])!=CUT):
        raise ValueError("The fixed .788 stage66 input changed")
    if not 0<ex(MONOMIAL_GAIN)<9*arb(3).sqrt()-12:
        raise ValueError("The length-weighted summed sine loss failed")
    with patch.multiple(previous,CUT=CUT,GAIN=GAIN):
        raw=previous.verify_low(state,tape["prices"])
    if not raw<ex(Q(8565759,10**9)):
        raise ValueError("The low raw diagnostic missed its directed bound")
    warm,repaired,analytic=tape["warm"],tape["repaired"],tape["analytic"]
    P.check_cover_partition([[row[0],None] for row in warm+repaired],analytic)
    for encoded in analytic:
        bounds=P.decode_box(encoded)
        sines=[a for a,_ in bounds[:3]]
        if not min(ex(Q(2,3)-sum(sines)/4).upper(),
                   ex(Q(2,3)-max(sines)/2).upper(),
                   ((3*arb(3).sqrt()/2-ex(sum(sines)))/ex(MONOMIAL_GAIN)).upper())<0:
            raise ValueError("A supposed analytic region is not empty")
    batches=[]
    for rows,prices in ((warm,tape["warm_prices"]),(repaired,tape["prices"])):
        p=["3"]+[entry for entry in prices if Q(entry)!=3]
        if all(Q(entry)!=3 for entry in prices):
            raise ValueError("The main required q=3 ellipse is missing")
        batches.extend((state,SET,p,part) for part in earlier.groups(rows,workers))
    top=max(map(P.a_row,pool.map(previous.directional_job,batches)))
    if not top<0:
        raise ValueError("Incomplete high-amplitude support")
    print("Fixed .788 stage66 gain",GAIN,"cutoff",CUT,"raw",raw,
          "signed upper",top,"exact high cells",len(warm)+len(repaired)+len(analytic),flush=True)

def dispatch(stage,tape,pool,workers):
    if tape["stage_index"]==66:
        replay(stage,tape,pool,workers)
    else:
        previous.dispatch(stage,tape,pool,workers)

authenticate=earlier.compiler(predecessor.verify,"<live .788 eleven-gain prefix>",{
    earlier.block:"                dispatch(state,tape,pool,workers)",
    'if stage_index==26:\n                state["spectrum"]':
        'if stage_index>=26:\n                state["spectrum"]',
    "        if stage_index==26:\n            raise CheckpointReached":
        "        if stage_index==66:\n            raise CheckpointReached",
    "if consumed!=[record[0] for record in SCOPES]:":"if tuple(consumed)!=STAGES:",
    "high.singleton.stage_limit(28)":"high.singleton.stage_limit(68)",
    "Complete directed .786 prefix through stage26 with relative reserve 1/4000":
        "Complete directed .788 prefix through stage66 at reserve 1/200000",
})
authenticate.__globals__.update(RATE=RATE,RESERVE=RESERVE,STAGES=STAGES,dispatch=dispatch)

def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=3)
    parser.add_argument("--fixed-late-only",action="store_true")
    args=parser.parse_args()
    if args.workers<1:
        parser.error("Choose at least one support worker")
    receipt=json.loads(lzma.decompress(RECEIPT.read_bytes()))
    if receipt["source_sha256"]!=proof_pins():
        raise ValueError("Changed exact proof sources")
    records=receipt["records"]
    if tuple(row["stage_index"] for row in records)!=STAGES or tuple(Q(row["gain"]) for row in records)!=GAINS:
        raise ValueError("Changed exact .788 gain sequence")
    ctx.prec=128
    if args.fixed_late_only:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            replay(records[-1]["stage"],records[-1],pool,args.workers)
    else:
        authenticate(records,args.workers)

if __name__=="__main__":
    main()
