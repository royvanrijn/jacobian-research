"""Replay the complete actual stage-37 gain at rho=197/250."""
from argparse import ArgumentParser
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb,ctx
import check_three_cell_stage30_directional_788 as previous
import check_three_cell_stage88_directional_786 as directional
import check_three_cell_stage100_directional_786 as ellipse
from three_cell_sine_full_resolvent import full_resolvent

earlier=previous.earlier
predecessor=previous.predecessor
P,signed,ex=previous.P,previous.signed,previous.ex
RATE,RESERVE=previous.RATE,previous.RESERVE
CUT,PRIMARY=Q(997,5000),Q(14,5)
STAGES=(*previous.STAGES,37)
RECEIPT=Path(__file__).with_name("three_cell_stage37_directional_788_verification.json.xz")

def proof_pins():
    sources=(Path(__file__),previous.RECEIPT,Path(directional.__file__),Path(ellipse.__file__))
    return previous.proof_pins() | directional.proof_pins() | {path.name:sha256(path.read_bytes()).hexdigest() for path in sources}


def ordinary_at_new_cut(job):
    with patch.object(earlier,"CUT",CUT),patch.object(earlier,"GAIN",PRIMARY):
        return earlier.ordinary_job(job)


def signed_at_new_cut(job):
    state,constants,rows,local,nodal=job
    gain=constants["GAIN"]
    with (patch.dict(earlier.blend_new.__globals__,{"ACTIVE_CUT":CUT,"GAIN":gain}),
          patch.dict(earlier.blend_local.__globals__,{"ACTIVE_CUT":CUT,"GAIN":gain})):
        if not nodal:
            return earlier.signed_job((state,constants,rows,local))
        with patch.object(signed.SignedFieldOracle,"integral",previous.nodal_integral):
            return earlier.signed_job((state,constants,rows,local))


def directional_probe_job(job):
    state,rows=job
    ctx.prec=128
    g=full_resolvent(ex(RATE),state,arb(3),reserve=ex(RESERVE),panels=1400)
    if not (g[0]>0 and g[2]>0 and g[3]>0):
        raise ValueError("Unverified full tilted branch")
    max_upper=arb(-100)
    for box,p,t,mesh,tag in rows:
        mode,Y,h,floor,data=tag
        constants={key:Q(value) for key,value in data.items()}
        expected={"RATE":RATE,"RESERVE":RESERVE,"GAIN":PRIMARY,"CUT":CUT,
                  "F1":Q(198581,100000),"FLOOR":Q(517,1000),"DELTA":Q(4,5)}
        if mode!="directional-probe" or constants!=expected:
            raise ValueError("Changed complementary probe calibration")
        with (patch.multiple(directional,**constants),patch.dict(ellipse.bound.__globals__,constants),
              patch.object(signed,"RESERVE",RESERVE)):
            shared=directional.prerequisites(state)
            value=ellipse.bound(state,box,p,*mesh,shared,Q(t),Q(floor),
                                Y,g[0].upper(),True,Q(h),g[1],g[2])
        if not (value.is_finite() and value<0):
            raise ValueError(f"Unverified complementary residual price: {box}: {value}")
        max_upper=max(max_upper,value.upper())
    return P.endpoints(max_upper)


def replay(state,tape,pool,workers):
    gain=Q(tape["gain"])
    if (tape["scope"]!=[str(RATE),str(RESERVE),37,str(gain)] or tape["stage"]!=state
            or gain not in (PRIMARY,Q(139,50),Q(69,25))):
        raise ValueError("The fixed .788 stage37 inputs changed")
    ordinary,signed_cells,analytic,repaired=(tape[key] for key in ("ordinary","signed","analytic","repaired"))
    if tuple(map(len,(ordinary,signed_cells,analytic)))!=(260,64,20):
        raise ValueError("Incomplete fixed stage37 cover")
    P.check_cover_partition([[row[1],row[2]] for row in ordinary+signed_cells]+
                            [[child[0],child[1]] for child,_ in repaired],
                            [row[0] for row in analytic])
    earlier.support_on_sine_boxes(state,[row[0] for row in analytic],PRIMARY)
    with patch.object(earlier,"CUT",CUT),patch.object(earlier,"GAIN",PRIMARY):
        raw=earlier.run_low(state,tape["prices"])
    if not raw<ex(Q(103048002,10**9)):
        raise ValueError("The low raw diagnostic missed its directed bound")
    constants={key:Q(value) for key,value in tape["constants"].items()}
    if constants["GAIN"]!=PRIMARY:
        raise ValueError("The base signed price scope differs")
    jobs=[(state,rows) for rows in earlier.groups(ordinary,workers)]
    ordinary_upper=max(P.a_row(row) for row in pool.map(ordinary_at_new_cut,jobs))
    batches=[(state,constants,rows,False,False) for rows in earlier.groups(signed_cells,workers)]
    groups=defaultdict(list)
    directional_rows=[]
    for i,((box,dyadic,t,mesh,cap,*flags),encoded_q) in enumerate(repaired):
        q=Q(encoded_q)
        if q<gain or q>PRIMARY:
            raise ValueError("A local signed witness does not imply the target gain")
        if flags==["nodal-gap"]:
            nodal=True
        elif not flags:
            nodal=False
        elif len(flags)==1 and flags[0][0]=="directional-probe":
            if q!=PRIMARY:
                raise ValueError("Changed the gain of a complementary residual probe")
            directional_rows.append([box,dyadic,t,mesh,flags[0]])
            continue
        else:
            raise ValueError("Unknown signed interpolation regime")
        groups[q,nodal].append([i,box,dyadic,t,*mesh])
    for (q,nodal),cells in groups.items():
        local=constants|{"GAIN":q}
        batches.extend((state,local,rows,True,nodal) for rows in earlier.groups(cells,workers))
    bounds=[P.a_row(row) for row in pool.map(signed_at_new_cut,batches)]
    if not directional_rows:
        raise ValueError("The complementary residual probe branch is missing")
    jobs=[(state,rows) for rows in earlier.groups(directional_rows,workers)]
    bounds.extend(P.a_row(row) for row in pool.map(directional_probe_job,jobs))
    signed_upper=max(bounds)
    if not (ordinary_upper<arb(9)/4 and signed_upper<0):
        raise ValueError("The full high-amplitude support comparison failed")
    print("Fixed .788 stage37 gain",gain,"cutoff",CUT,"raw",raw,
          "ordinary upper",ordinary_upper,"signed upper",signed_upper,flush=True)


def dispatch(stage,tape,pool,workers):
    idx=tape["stage_index"]
    if idx==37:
        replay(stage,tape,pool,workers)
    else:
        previous.dispatch(stage,tape,pool,workers)


authenticate=earlier.compiler(predecessor.verify,"<live .788 seven-gain prefix>",{
    earlier.block:"                dispatch(state,tape,pool,workers)",
    'if stage_index==26:\n                state["spectrum"]':
        'if stage_index>=26:\n                state["spectrum"]',
    "        if stage_index==26:\n            raise CheckpointReached":
        "        if stage_index==37:\n            raise CheckpointReached",
    "if consumed!=[record[0] for record in SCOPES]:":"if tuple(consumed)!=STAGES:",
    "high.singleton.stage_limit(28)":"high.singleton.stage_limit(39)",
    "Complete directed .786 prefix through stage26 with relative reserve 1/4000":
        "Complete directed .788 prefix through stage37 at reserve 1/200000",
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
    if (tuple(row["stage_index"] for row in records)!=STAGES
            or tuple(Q(row["gain"]) for row in records[:-1])!=previous.GAINS):
        raise ValueError("Changed exact .788 gain sequence")
    ctx.prec=128
    if args.fixed_late_only:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            replay(records[-1]["stage"],records[-1],pool,args.workers)
    else:
        authenticate(records,args.workers)


if __name__=="__main__":
    main()
