"""Replay the complete actual stage-43 gain at rho=197/250."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_stage37_directional_788 as previous
import check_three_cell_joint_signed_sine_pricing as joint
from three_cell_sine_full_resolvent import full_resolvent

earlier,predecessor=previous.earlier,previous.predecessor
P,signed,ex=previous.P,previous.signed,previous.ex
base,ellipse=previous.directional,previous.ellipse
RATE,RESERVE=previous.RATE,previous.RESERVE
GAIN,CUT=Q(59,20),Q(903,5000)
STAGES=(*previous.STAGES,43)
RECEIPT=Path(__file__).with_name("three_cell_stage43_directional_788_verification.json.xz")
MONOMIAL_GAIN=earlier.SQRT3_LOSS
SET={"RATE":RATE,"RESERVE":RESERVE,"GAIN":GAIN,"CUT":CUT,
     "F1":Q(216561,100000),"FLOOR":Q(649,1000),"DELTA":Q(17,20)}
compiler=P.phase.base.rescale
raw_summed=compiler(base.local_raw_cap, "<local summed three-sine bound>", {
    "    mean=ex": "    raw=min(raw,((3*arb(3).sqrt()/2-ex(sum(sine_lower)))/ex(SUMMED_GAIN)).upper())\n    mean=ex",
})
bound_summed=compiler(ellipse.bound, "<ellipse with summed sine bound>", {})
bound_summed.__globals__["local_raw_cap"]=raw_summed
raw_summed.__globals__["SUMMED_GAIN"]=MONOMIAL_GAIN

def proof_pins():
    sources=(Path(__file__),previous.RECEIPT,Path(joint.__file__),Path(ellipse.__file__))
    return previous.proof_pins() | joint.proof_pins() | {
        path.name:sha256(path.read_bytes()).hexdigest() for path in sources}

def ordinary_job(job):
    with patch.multiple(previous,CUT=CUT,PRIMARY=GAIN):
        return previous.ordinary_at_new_cut(job)

def scalar_job(job):
    state,constants,rows=job
    with patch.object(previous,"CUT",CUT):
        return previous.signed_at_new_cut((state,constants,rows,False,False))

def dictionary_job(job):
    state,witness,rows=job
    ctx.prec=128
    top=arb(-100)
    with patch.multiple(signed,GAIN=GAIN,CUT=CUT,RESERVE=RESERVE):
        metric=joint.verified_metric(state,witness,12)
        for box,prices,coefficients,panels,grid in rows:
            if len(prices)!=12 or any(type(v) is not int for v in prices):
                raise ValueError("Invalid inherited directional prices")
            if (panels,grid) not in ((380,54),(760,95)):
                raise ValueError("Unexpected dictionary mesh")
            field=joint.make_field(metric,coefficients)
            oracle=signed.SignedFieldOracle(state,ex(RATE),panels,grid,field)
            cap=signed.box_upper(oracle,state,P.decode_box(box),[arb(v)/(1<<27) for v in prices])
            if not (cap.is_finite() and cap<arb(9)/4):
                raise ValueError(f"Unverified dictionary leaf: {box}: {cap}")
            top=max(top,cap.upper())
    return P.endpoints(top)

def directional_job(job):
    state,rows=job
    ctx.prec=128
    g=full_resolvent(ex(RATE),state,arb(3),reserve=ex(RESERVE),panels=1400)
    if not (g[0]>0 and g[2]>0 and g[3]>0):
        raise ValueError("Unverified full tilted branch")
    top=arb(-100)
    with (patch.object(signed,"RESERVE",RESERVE),patch.multiple(base,**SET),
          patch.dict(bound_summed.__globals__,SET),patch.dict(raw_summed.__globals__,SET)):
        shared=base.prerequisites(state)
        for box,p,Y,t,h,fl,mesh in rows:
            if len(p)!=11 or any(type(v) is not int for v in p):
                raise ValueError("Invalid complementary residual prices")
            if tuple(mesh) not in ((380,54),(760,95),(1500,190)):
                raise ValueError("Unexpected complementary residual mesh")
            cap=bound_summed(state,box,p,*mesh,shared,Q(t),Q(fl),
                             Y,g[0].upper(),True,Q(h),g[1],g[2])
            if not (cap.is_finite() and cap<0):
                raise ValueError(f"Unverified complementary residual price: {box}: {cap}")
            top=max(top,cap.upper())
    return P.endpoints(top)

def replay(state,tape,pool,workers):
    if (tape["scope"]!=[str(RATE),str(RESERVE),43,str(GAIN)] or tape["stage"]!=state
            or Q(tape["low_cut"])!=CUT):
        raise ValueError("The fixed .788 stage43 inputs changed")
    if not 9*arb(3).sqrt()-12>ex(MONOMIAL_GAIN):
        raise ValueError("The length-weighted summed sine loss failed")
    ordinary,scalar,analytic,dictionary,repairs=(tape[key] for key in
                                       ("ordinary","signed","analytic","dictionary","repaired"))
    P.check_cover_partition([[row[1],None] for row in ordinary+scalar]+
                            [[row[0],None] for row in dictionary+repairs],
                            [row[0] for row in analytic])
    earlier.support_on_sine_boxes(state,[row[0] for row in analytic],GAIN)
    with patch.multiple(earlier,CUT=CUT,GAIN=GAIN):
        raw=earlier.run_low(state,tape["prices"])
    if not raw<ex(Q(77003624,10**9)):
        raise ValueError("The low raw diagnostic missed its directed bound")
    constants={key:Q(value) for key,value in tape["constants"].items()}
    want={key:value for key,value in SET.items() if key!="CUT"}|{"DELTA":Q(429,500)}
    if constants!=want:
        raise ValueError("The inherited signed price scope differs")
    price_batches=[(state,rows) for rows in earlier.groups(ordinary,workers)]
    plain=list(map(P.a_row,pool.map(ordinary_job,price_batches)))
    dictionary_batches=[(state,tape["dictionary_witness"],rows)
                        for rows in earlier.groups(dictionary,workers)]
    plain.extend(map(P.a_row,pool.map(dictionary_job,dictionary_batches)))
    scalar_batches=[(state,constants,rows) for rows in earlier.groups(scalar,workers)]
    bounds=list(map(P.a_row,pool.map(scalar_job,scalar_batches)))
    repairs_batches=[(state,rows) for rows in earlier.groups(repairs,workers)]
    bounds.extend(map(P.a_row,pool.map(directional_job,repairs_batches)))
    ordinary_upper,signed_upper=max(plain),max(bounds)
    if not (ordinary_upper<arb(9)/4 and signed_upper<0):
        raise ValueError("The full high-amplitude support comparison failed")
    print("Fixed .788 stage43 gain",GAIN,"cutoff",CUT,"raw",raw,
          "ordinary upper",ordinary_upper,"signed upper",signed_upper,
          "counts",tuple(map(len,(ordinary,scalar,analytic,dictionary,repairs))),flush=True)

def dispatch(stage,tape,pool,workers):
    if tape["stage_index"]==43:
        replay(stage,tape,pool,workers)
    else:
        previous.dispatch(stage,tape,pool,workers)

authenticate=earlier.compiler(predecessor.verify,"<live .788 eight-gain prefix>",{
    earlier.block:"                dispatch(state,tape,pool,workers)",
    'if stage_index==26:\n                state["spectrum"]':
        'if stage_index>=26:\n                state["spectrum"]',
    "        if stage_index==26:\n            raise CheckpointReached":
        "        if stage_index==43:\n            raise CheckpointReached",
    "if consumed!=[record[0] for record in SCOPES]:":"if tuple(consumed)!=STAGES:",
    "high.singleton.stage_limit(28)":"high.singleton.stage_limit(45)",
    "Complete directed .786 prefix through stage26 with relative reserve 1/4000":
        "Complete directed .788 prefix through stage43 at reserve 1/200000",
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
    expected=previous.previous.GAINS+(previous.PRIMARY,GAIN)
    if tuple(row["stage_index"] for row in records)!=STAGES or tuple(Q(row["gain"]) for row in records)!=expected:
        raise ValueError("Changed exact .788 gain sequence")
    ctx.prec=128
    if args.fixed_late_only:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            replay(records[-1]["stage"],records[-1],pool,args.workers)
    else:
        authenticate(records,args.workers)

if __name__=="__main__":
    main()
