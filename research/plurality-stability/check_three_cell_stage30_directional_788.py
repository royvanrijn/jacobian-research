"""Replay the sixth complete .788 gain on the exact stage-30 state."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb,ctx
import check_three_cell_early_directional_788 as earlier

P,signed,ex=earlier.P,earlier.signed,earlier.ex
predecessor=earlier.predecessor
compiler=earlier.compiler
RATE,RESERVE=earlier.RATE,earlier.RESERVE
GAIN,CUT=Q(13,5),Q(2207,10000)
STAGES=(*earlier.STAGES,30)
GAINS=(*earlier.GAINS,GAIN)
RECEIPT=Path(__file__).with_name("three_cell_stage30_directional_788_verification.json.xz")

def proof_pins():
    sources=(Path(__file__),earlier.RECEIPT)
    return earlier.proof_pins() | {path.name:sha256(path.read_bytes()).hexdigest() for path in sources}


@lru_cache(maxsize=8)
def adjacent(n):
    def index(i,j):
        return i*(n+1)-i*(i-1)//2+j
    graph=[[] for _ in range((n+1)*(n+2)//2)]
    count=0
    for i in range(n):
        for j in range(n-i):
            triangles=[(index(i,j),index(i+1,j),index(i,j+1))]
            if i+j<n-1:
                triangles.append((index(i+1,j),index(i,j+1),index(i+1,j+1)))
            for triangle in triangles:
                count+=1
                for vertex in triangle:
                    graph[vertex].append(triangle)
    if count!=n*n:
        raise ValueError("Invalid triangular nodal adjacency")
    return graph


def sample_triangle_max(oracle,table,i,sine_scale,raw_factor,residual_price):
    values=[table[i,j].upper() for j in range(table.ncols())]
    best=max(values)
    w=oracle.samples[i,0]
    W=oracle.samples[i,1]
    L=(w*(sine_scale-2*raw_factor)+2*residual_price*W).upper()
    if L<=0:
        return best
    Qm=(2*L/oracle.grid**2).upper()
    if not Qm>0:
        raise ValueError("Nonpositive angular interpolation modulus")
    near=(j for j,v in enumerate(values) if not v+Qm/6<=best)
    candidates={tri for j in near for tri in adjacent(oracle.grid)[j]}
    high=best
    for tri in candidates:
        _,second,top=sorted(values[j] for j in tri)
        deficit=(Qm/2-(top-second)).nonnegative_part()
        high=max(high,(top+signed.square_enclosure(deficit)/(3*Qm/2)).upper())
    return high


nodal_integral=compiler(signed.SignedFieldOracle.integral,"<nodal-gap triangle interpolation>",{
    "    values = [max(table[i, j].upper() for j in range(table.ncols()))\n"
    "              for i in range(table.nrows())]":
        "    scale=arb.pi()**2*max(arb(0), *(value.upper() for value in sine))\n"
        "    values=[sample_triangle_max(self,table,i,scale,raw_factor,residual_price)\n"
        "            for i in range(table.nrows())]",
    "    interpolation = (arb.pi()**2*sine_curvature+2*residual_price*self.weight_mass)/(3*self.grid**2)":
        "    interpolation = arb(0)",
})
nodal_integral.__globals__["sample_triangle_max"]=sample_triangle_max


def ordinary_at_new_cut(job):
    with patch.object(earlier,"CUT",CUT),patch.object(earlier,"GAIN",GAIN):
        return earlier.ordinary_job(job)


def signed_at_new_cut(job):
    state,constants,rows,local,nodal=job
    with (patch.dict(earlier.blend_new.__globals__,{"ACTIVE_CUT":CUT,"GAIN":GAIN}),
          patch.dict(earlier.blend_local.__globals__,{"ACTIVE_CUT":CUT,"GAIN":GAIN})):
        if not nodal:
            return earlier.signed_job((state,constants,rows,local))
        with patch.object(signed.SignedFieldOracle,"integral",nodal_integral):
            return earlier.signed_job((state,constants,rows,local))


def replay(state,tape,pool,workers):
    if tape["scope"]!=[str(RATE),str(RESERVE),30,str(GAIN)] or tape["stage"]!=state:
        raise ValueError("The fixed .788 stage30 inputs changed")
    ordinary,signed_cells,analytic,repaired=(tape[key] for key in ("ordinary","signed","analytic","repaired"))
    if tuple(map(len,(ordinary,signed_cells,analytic,repaired)))!=(181,48,17,68):
        raise ValueError("Incomplete fixed stage30 cover")
    P.check_cover_partition([[row[1],row[2]] for row in ordinary+signed_cells]+
                            [[row[0],row[1]] for row in repaired],
                            [row[0] for row in analytic])
    earlier.support_on_sine_boxes(state,[row[0] for row in analytic],GAIN)
    with patch.object(earlier,"CUT",CUT),patch.object(earlier,"GAIN",GAIN):
        raw=earlier.run_low(state,tape["prices"])
    if not raw<ex(Q(136825793,10**9)):
        raise ValueError("The low raw diagnostic missed its directed bound")
    constants={key:Q(value) for key,value in tape["constants"].items()}
    jobs=[(state,rows) for rows in earlier.groups(ordinary,workers)]
    ordinary_upper=max(P.a_row(row) for row in pool.map(ordinary_at_new_cut,jobs))
    batches=[(state,constants,rows,False,False) for rows in earlier.groups(signed_cells,workers)]
    regular,nodal=[],[]
    for i,(box,dyadic,t,mesh,cap,*flags) in enumerate(repaired):
        if flags==["nodal-gap"]:
            nodal.append([i,box,dyadic,t,*mesh])
        elif not flags:
            regular.append([i,box,dyadic,t,*mesh])
        else:
            raise ValueError("Unknown signed interpolation regime")
    if len(nodal)!=2:
        raise ValueError("Changed the nodal-gap replay branch")
    batches.extend((state,constants,part,True,False) for part in earlier.groups(regular,workers))
    batches.append((state,constants,nodal,True,True))
    signed_upper=max(P.a_row(row) for row in pool.map(signed_at_new_cut,batches))
    if not (ordinary_upper<arb(9)/4 and signed_upper<0):
        raise ValueError("The full high-amplitude support comparison failed")
    print("Fixed .788 stage30 gain 13/5, cutoff",CUT,"raw",raw,
          "ordinary upper",ordinary_upper,"signed upper",signed_upper,flush=True)


def dispatch(stage,tape,pool,workers):
    idx=tape["stage_index"]
    if idx==30:
        replay(stage,tape,pool,workers)
    elif idx==26:
        earlier.replay_later(stage,tape,pool,workers)
    else:
        earlier.replay_earlier(stage,tape,pool,workers)


authenticate=compiler(predecessor.verify,"<live .788 six-gain prefix>",{
    earlier.block:"                dispatch(state,tape,pool,workers)",
    'if stage_index==26:\n                state["spectrum"]':
        'if stage_index>=26:\n                state["spectrum"]',
    "        if stage_index==26:\n            raise CheckpointReached":
        "        if stage_index==30:\n            raise CheckpointReached",
    "if consumed!=[record[0] for record in SCOPES]:":"if tuple(consumed)!=STAGES:",
    "high.singleton.stage_limit(28)":"high.singleton.stage_limit(32)",
    "Complete directed .786 prefix through stage26 with relative reserve 1/4000":
        "Complete directed .788 prefix through stage30 at reserve 1/200000",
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
    if tuple((row["stage_index"],Q(row["gain"])) for row in records)!=tuple(zip(STAGES,GAINS)):
        raise ValueError("Changed exact .788 gain sequence")
    ctx.prec=128
    if args.fixed_late_only:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            replay(records[-1]["stage"],records[-1],pool,args.workers)
    else:
        authenticate(records,args.workers)


if __name__=="__main__":
    main()
