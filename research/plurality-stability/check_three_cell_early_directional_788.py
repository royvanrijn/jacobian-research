"""Replay the five full early gains at rho=197/250 and reserve 1/200000."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb, ctx, fmpq_mat
import check_three_cell_early_hybrid_786 as predecessor
import check_three_cell_profile_sine_78_singleton as singleton
from check_three_cell_profile_sine_mean_cap import supports
import check_three_cell_signed_spectral_sine_support as signed
from three_cell_sine_full_resolvent import full_resolvent

RATE, RESERVE = Q(197,250), Q(1,200000)
CUT, GAIN = Q(2199,10000), Q(12,5)
STAGES = (6,11,15,20,26)
GAINS = (Q(59,40),Q(87,50),Q(2),Q(11,5),GAIN)
RECEIPT = Path(__file__).with_name("three_cell_early_directional_788_verification.json.xz")
P=predecessor.proof
ex=P.exact
compiler=P.phase.base.rescale
SQRT3_LOSS=Q(3588457,1000000)
SQRT3_HALF=Q(433013,500000)


def proof_pins():
    path=Path(__file__)
    return predecessor.proof_pins() | {path.name:sha256(path.read_bytes()).hexdigest()}


def support_on_sine_boxes(state,boxes,q):
    # Closed, bounded rational polytopes. The objective is convex.
    if not (ex(SQRT3_HALF)>arb(3).sqrt()/2 and ex(SQRT3_LOSS)<9*arb(3).sqrt()-12):
        raise ValueError("Nonconservative sharp sine comparison")
    from itertools import combinations
    for encoded in boxes:
        box=P.decode_box(encoded)
        raw=Q.from_float(state["mu_raw_profile_upper"])
        vectors=[]
        for j,(lo,hi) in enumerate(box[:3]):
            e=[Q(int(i==j)) for i in range(4)]
            vectors.extend(((e.copy(),hi),([-x for x in e],-lo)))
            e[3]=Q(2)
            vectors.append((e,Q(4,3)))
        vectors.extend((
            ([0,0,0,-1],Q(0)),([0,0,0,1],raw),
            ([1,1,1,4],Q(8,3)),([1,1,1,SQRT3_LOSS],3*SQRT3_HALF),
        ))
        for active in combinations(vectors,4):
            matrix=fmpq_mat([[str(v) for v in vector] for vector,_ in active])
            rhs=fmpq_mat([[str(bound)] for _,bound in active])
            try:
                trial=matrix.solve(rhs)
            except ZeroDivisionError:
                continue
            x=[Q(str(trial[i,0])) for i in range(4)]
            if not all(sum(a*b for a,b in zip(row,x,strict=True))<=bound
                       for row,bound in vectors):
                continue
            if sum(v*v for v in x[:3])+(Q(11,4)+q)*x[3]>=Q(9,4):
                raise ValueError(f"A sine/current raw corner exceeds 9/4 in {encoded}")


def run_low(state,prices):
    # Every ellipse controls the same tilted mean of the same profile.
    A=ex(CUT)
    rows=[]
    for p in prices:
        full=full_resolvent(ex(RATE),state,ex(Q(p)),reserve=ex(RESERVE),panels=1400)
        if not (full[0]>0 and full[2]>0 and full[3]>0):
            raise ValueError(f"Unverified full tilt price {p}")
        rows.append(full[:3])
    raw=min(arb(state["mu_raw_profile_upper"]).upper(),*((a*A**2).upper() for a,_,_ in rows))
    mean=min(arb(state["mu_mean_upper"]).upper(),
             (P.a_row(state["bank"]["mean_coefficient"])*A).upper())
    for i in range(192):
        Rlo,Rhi=(raw*i/192).lower(),(raw*(i+1)/192).upper()
        m=min(mean,*((abs(c).upper()*A+((a*A*A-Rlo).nonnegative_part()*b.upper()).sqrt()).upper()
                    for a,c,b in rows))
        if not supports(Rhi,m,GAIN):
            raise ValueError(f"The first-tilt low branch failed in bin {i}")
    return raw


def groups(rows,n):
    k=(len(rows)+n-1)//n
    return [rows[i:i+k] for i in range(0,len(rows),k)]


def ordinary_job(job):
    state,rows=job
    ctx.prec=128
    oracles={}
    upper=arb(-100)
    for _,box,dyadic,panels,grid in rows:
        key=(panels,grid)
        if key not in oracles:
            oracles[key]=P.SupportOracle(state,ex(RATE),panels,grid)
        cell=P.decode_box(box)
        cell[3]=tuple(CUT+z*(Q(state["amplitude_bound"])-CUT) for z in cell[3])
        cell[4]=tuple(ex(z)*arb.pi()/3 for z in cell[4])
        prices=[arb(v)/(1<<27) for v in dyadic]
        value,_=P.check_box(oracles[key],state,cell,prices,ex(GAIN))
        if not value<arb(9)/4:
            raise ValueError(f"An ordinary high box failed {box}: {value}")
        upper=max(upper,value.upper())
    return P.endpoints(upper)


blend_new=compiler(predecessor.blend_bound,"<.788 high cutoff>",{
    "cut=Q(201,1000)":"cut=ACTIVE_CUT",
})
blend_local=compiler(blend_new,"<.788 local raw high bound>",{
    '        bound+=raw*ex(stage["mu_raw_profile_upper"])':
        "        local_cap = min(ex(stage['mu_raw_profile_upper']).upper(),"
        "                   (arb(2)/3-sum(lo)/4).upper(),"
        "                   (arb(2)/3-max(lo)/2).upper(),"
        "                   ((3*arb(3).sqrt()/2-sum(lo))/ex(SQRT3_LOSS)).upper())\n"
        "        bound+=raw*local_cap",
})
for f in (blend_new,blend_local):
    f.__globals__.update(ACTIVE_CUT=CUT,SQRT3_LOSS=SQRT3_LOSS)


def signed_job(job):
    state,constants,rows,local=job
    ctx.prec=128
    upper=arb(-100)
    bound=blend_local if local else blend_new
    with (patch.multiple(predecessor,**constants),patch.object(signed,"RESERVE",RESERVE),
          patch.dict(bound.__globals__,constants)):
        metric=predecessor.prerequisites(state)
        for tag,box,dyadic,t,panels,grid in rows:
            value=bound(state,box,dyadic,panels,grid,metric,Q(t))
            if not value<0:
                raise ValueError(f"Signed high cell {tag} failed: {value}")
            upper=max(upper,value.upper())
    return P.endpoints(upper)


def replay_earlier(state,tape,pool,workers):
    index=tape["stage_index"]
    coverage=tape["cover"]
    q=Q(tape["gain"])
    P.check_cover_partition(coverage["passed"],coverage["rejected"])
    support_on_sine_boxes(state,coverage["rejected"],q)
    raw=singleton.resolvent.low_branch(state,ex(Q(tape["resolvent_price"])),ex(RATE),Q(tape["low_a"]),q)
    batches=groups(coverage["passed"],workers)
    jobs=[(state,tape|{"cover":{"passed":rows,"rejected":[]}},0) for rows in batches]
    actual=max(row[0] for row in pool.map(singleton.support_chunk,jobs))
    if not actual<2.25:
        raise ValueError("An early original-root price exceeds 9/4")
    print("Fixed .788 gain",index,q,"low raw",raw,"high cap",actual,flush=True)


def replay_later(state,tape,pool,workers):
    if tape["scope"]!=[str(RATE),str(RESERVE),26,str(GAIN)] or tape["stage"]!=state:
        raise ValueError("The fixed .788 stage26 inputs changed")
    ordinary,signed_cells,analytic,repaired=(tape[key] for key in ("ordinary","signed","analytic","repaired"))
    if tuple(map(len,(ordinary,signed_cells,analytic,repaired)))!=(184,29,12,40):
        raise ValueError("Incomplete fixed stage26 cover")
    P.check_cover_partition([[row[1],row[2]] for row in ordinary+signed_cells]+
                            [[row[0],row[1]] for row in repaired],
                            [row[0] for row in analytic])
    support_on_sine_boxes(state,[row[0] for row in analytic],GAIN)
    raw=run_low(state,tape["prices"])
    if not raw<ex(Q(145631446,10**9)):
        raise ValueError("The low raw diagnostic missed its directed bound")
    constants={key:Q(value) for key,value in tape["constants"].items()}
    jobs=[(state,rows) for rows in groups(ordinary,workers)]
    ordinary_upper=max(P.a_row(row) for row in pool.map(ordinary_job,jobs))
    ordinary_signed=[(state,constants,rows,False) for rows in groups(signed_cells,workers)]
    repaired_rows=[[i,box,dyadic,t,*mesh] for i,(box,dyadic,t,mesh,_) in enumerate(repaired)]
    repaired_jobs=[(state,constants,rows,True) for rows in groups(repaired_rows,workers)]
    signed_upper=max(P.a_row(row) for row in pool.map(signed_job,ordinary_signed+repaired_jobs))
    if not (ordinary_upper<arb(9)/4 and signed_upper<0):
        raise ValueError("The full high-amplitude support comparison failed")
    print("Fixed .788 stage26 gain 12/5, cutoff",CUT,"raw",raw,
          "ordinary upper",ordinary_upper,"signed upper",signed_upper,flush=True)


block="""                if stage_index==26:
                    hybrid(state,tape,pool,workers)
                else:
                    cap,priced,analytic,_=high.singleton.check_parallel(pool,workers,ex(RATE),state,tape)
                    if not (cap<2.25 and (priced,analytic)==SCOPES[len(consumed)][2:]):
                        raise ValueError("Unverified exact ordinary stage")
                    print("Fixed .786 stage",stage_index,"gain",tape["gain"],"upper",cap,flush=True)"""

authenticate=compiler(predecessor.verify,"<live .788 five-gain prefix>",{
    block:"                (replay_later if stage_index==26 else replay_earlier)(state,tape,pool,workers)",
    "if consumed!=[record[0] for record in SCOPES]:":"if tuple(consumed)!=STAGES:",
    "Complete directed .786 prefix through stage26 with relative reserve 1/4000":
        "Complete directed .788 prefix at reserve 1/200000",
})
authenticate.__globals__.update(RATE=RATE,RESERVE=RESERVE,STAGES=STAGES,
                                replay_later=replay_later,replay_earlier=replay_earlier)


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
            replay_later(records[-1]["stage"],records[-1],pool,args.workers)
    else:
        authenticate(records,args.workers)


if __name__=="__main__":
    main()
