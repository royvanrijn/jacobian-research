"""Replay the complete actual stage-50 gain at rho=197/250."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import ctx
import check_three_cell_stage43_directional_788 as previous

earlier,predecessor=previous.earlier,previous.predecessor
P,ex=previous.P,previous.ex
RATE,RESERVE=previous.RATE,previous.RESERVE
GAIN,CUT=Q(31,10),Q(1541,10000)
STAGES=(*previous.STAGES,50)
GAINS=(*previous.previous.previous.GAINS,previous.previous.PRIMARY,previous.GAIN,GAIN)
RECEIPT=Path(__file__).with_name("three_cell_stage50_directional_788_verification.json.xz")
SET={"RATE":RATE,"RESERVE":RESERVE,"GAIN":GAIN,"CUT":CUT,
     "F1":Q(229891,100000),"FLOOR":Q(371,500),"DELTA":Q(43,50)}

def proof_pins():
    sources=(Path(__file__),previous.RECEIPT)
    return previous.proof_pins() | {path.name:sha256(path.read_bytes()).hexdigest() for path in sources}

def directional_job(job):
    with patch.object(previous,"SET",SET):
        return previous.directional_job(job)

def replay(state,tape,pool,workers):
    if (tape["scope"]!=[str(RATE),str(RESERVE),50,str(GAIN)] or tape["stage"]!=state
            or {k:Q(v) for k,v in tape["constants"].items()}!=SET or Q(tape["low_cut"])!=CUT):
        raise ValueError("The fixed .788 stage50 inputs changed")
    if not 9*previous.arb(3).sqrt()-12>ex(previous.MONOMIAL_GAIN):
        raise ValueError("The length-weighted summed sine loss failed")
    repaired=tape["repaired"]
    P.check_cover_partition([[row[0],None] for row in repaired],[])
    with patch.multiple(earlier,CUT=CUT,GAIN=GAIN):
        raw=earlier.run_low(state,tape["prices"])
    if not raw<ex(Q(52285498,10**9)):
        raise ValueError("The low raw diagnostic missed its directed bound")
    batches=[(state,rows) for rows in earlier.groups(repaired,workers)]
    top=max(map(P.a_row,pool.map(directional_job,batches)))
    if not top<0:
        raise ValueError("Incomplete high-amplitude support")
    print("Fixed .788 stage50 gain",GAIN,"cutoff",CUT,"raw",raw,
          "signed upper",top,"exact high cells",len(repaired),flush=True)

def dispatch(stage,tape,pool,workers):
    if tape["stage_index"]==50:
        replay(stage,tape,pool,workers)
    else:
        previous.dispatch(stage,tape,pool,workers)

authenticate=earlier.compiler(predecessor.verify,"<live .788 nine-gain prefix>",{
    earlier.block:"                dispatch(state,tape,pool,workers)",
    'if stage_index==26:\n                state["spectrum"]':
        'if stage_index>=26:\n                state["spectrum"]',
    "        if stage_index==26:\n            raise CheckpointReached":
        "        if stage_index==50:\n            raise CheckpointReached",
    "if consumed!=[record[0] for record in SCOPES]:":"if tuple(consumed)!=STAGES:",
    "high.singleton.stage_limit(28)":"high.singleton.stage_limit(52)",
    "Complete directed .786 prefix through stage26 with relative reserve 1/4000":
        "Complete directed .788 prefix through stage50 at reserve 1/200000",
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
