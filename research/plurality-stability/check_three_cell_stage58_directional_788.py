"""Replay the actual q329/100 stage58 gain by clipping a strict stronger cover."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb,ctx
import check_three_cell_stage50_directional_788 as previous
from three_cell_sine_full_resolvent import full_resolvent

earlier,predecessor=previous.earlier,previous.predecessor
P,ex=previous.P,previous.ex
base,ellipse=previous.previous.base,previous.previous.ellipse
signed=base.signed
RATE,RESERVE=previous.RATE,previous.RESERVE
GAIN,CUT=Q(329,100),Q(107,1000)
STRONG,START=Q(33,10),Q(507,5000)
STAGES=(*previous.STAGES,58)
GAINS=(*previous.GAINS,GAIN)
RECEIPT=Path(__file__).with_name("three_cell_stage58_directional_788_verification.json.xz")
MONOMIAL_GAIN=earlier.SQRT3_LOSS
SET={"RATE":RATE,"RESERVE":RESERVE,"GAIN":STRONG,"CUT":START,
     "F1":Q(243051,100000),"FLOOR":Q(829,1000),"DELTA":Q(43,50)}

def proof_pins():
    sources=(Path(__file__),previous.RECEIPT,Path(ellipse.__file__),
             Path(full_resolvent.__code__.co_filename))
    return previous.proof_pins() | {path.name:sha256(path.read_bytes()).hexdigest() for path in sources}

def negative_radial_charge(raw_cap,mean_cap,amax,ellipses):
    s=(arb(2)/3).sqrt()
    if not (raw_cap>=0 and amax>=0 and 0<=mean_cap<s/2):
        raise ValueError("Invalid joint radial charge input")
    if any(not (M>0 and v>0) for M,c,v in ellipses):
        raise ValueError("Degenerate projected ellipse")
    cap=mean_cap.upper()
    charges=[]
    for i in range(64):
        lo=(cap*i/64).lower()
        hi=(cap*(i+1)/64).upper()
        if not hi<s/2:
            raise ValueError("Nonmonotone projected mean bin")
        R=raw_cap.upper()
        for M,c,v in ellipses:
            shift=(abs(c).upper()*amax.upper()).upper()
            dist=max(arb(0),(lo-shift).lower())
            limit=(M.upper()*signed.square_enclosure(amax.upper())
                   -signed.square_enclosure(dist)/v.upper()).upper()
            R=min(R,limit)
        if R<0:
            continue
        charges.append((3*R+2*s*hi-2*signed.square_enclosure(hi)).upper())
    if not charges:
        raise ValueError("All projected mean cells were empty")
    return max(charges)

compiler=P.phase.base.rescale
raw=compiler(base.local_raw_cap, "<local joint ellipse sine bound>", {
    "    mean=ex": "    raw=min(raw,((3*arb(3).sqrt()/2-ex(sum(sine_lower)))/ex(SUMMED_GAIN)).upper())\n    mean=ex",
    "    s=(1-q/2).upper()": """    if amplitude_cut:
        radial=JOINT(raw,mean,ex(amplitude),POOLS)
        s=min((1-q/2).upper(),((arb(2)/3+radial)/2).upper())
    else:
        s=(1-q/2).upper()""",
})
bound=compiler(ellipse.bound, "<ellipse with joint sine bound>", {})
bound.__globals__["local_raw_cap"]=raw
raw.__globals__.update(SUMMED_GAIN=MONOMIAL_GAIN,JOINT=negative_radial_charge)

def verify_low(state,prices):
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
    for i in range(512):
        Rlo,Rhi=(raw*i/512).lower(),(raw*(i+1)/512).upper()
        m=min(mean,*((abs(c).upper()*A+((a*A*A-Rlo).nonnegative_part()*b.upper()).sqrt()).upper()
                    for a,c,b in rows))
        if not earlier.supports(Rhi,m,GAIN):
            raise ValueError(f"The first-tilt low branch failed in bin {i}")
    return raw

def directional_job(job):
    state,constants,prices,rows=job
    ctx.prec=128
    pools=[]
    for p in prices:
        g=full_resolvent(ex(RATE),state,ex(Q(p)),reserve=ex(RESERVE),panels=1400)
        if not (g[0]>0 and g[2]>0 and g[3]>0):
            raise ValueError(f"Unverified full tilted branch, price {p}")
        pools.append(g[:3])
    price3=pools[0]
    if Q(prices[0])!=3:
        raise ValueError("Changed the comparison ellipse")
    top=arb(-100)
    with (patch.object(signed,"RESERVE",RESERVE),patch.multiple(base,**constants),
          patch.dict(bound.__globals__,constants),patch.dict(raw.__globals__,constants|{"POOLS":pools})):
        shared=base.prerequisites(state)
        for box,p,Y,t,h,fl,mesh in rows:
            if len(p)!=11 or any(type(v) is not int for v in p):
                raise ValueError("Invalid complementary residual prices")
            if tuple(mesh) not in ((380,54),(760,95),(1500,190)):
                raise ValueError("Unexpected complementary residual mesh")
            cap=bound(state,box,p,*mesh,shared,Q(t),Q(fl),
                      Y,price3[0].upper(),True,Q(h),price3[1],price3[2])
            if not (cap.is_finite() and cap<0):
                raise ValueError(f"Unverified complementary residual price: {box}: {cap}")
            top=max(top,cap.upper())
    return P.endpoints(top)

def replay(state,tape,pool,workers):
    if (tape["scope"]!=[str(RATE),str(RESERVE),58,str(GAIN)] or tape["stage"]!=state
            or {k:Q(v) for k,v in tape["strong_constants"].items()}!=SET
            or Q(tape["low_cut"])!=CUT):
        raise ValueError("The fixed .788 stage58 input changed")
    if not 0<ex(MONOMIAL_GAIN)<9*arb(3).sqrt()-12:
        raise ValueError("The length-weighted summed sine loss failed")
    raw=verify_low(state,tape["prices"])
    if not raw<ex(Q(23465707,10**9)):
        raise ValueError("The low raw diagnostic missed its directed bound")
    Amax=Q(state["amplitude_bound"])
    if not 0<START<CUT<Amax:
        raise ValueError("Improper amplitude cutoffs")
    strong=tape["strong"]
    weak=tape["weak"]
    cover=[[row[0],None] for row in weak]
    for cell,*_ in strong:
        x=P.decode_box(cell)
        lo,hi=(START+j*(Amax-START) for j in x[3])
        if hi<=CUT:
            raise ValueError("Irrelevant inherited cell")
        x[3]=(max(lo,CUT)-CUT)/(Amax-CUT),(hi-CUT)/(Amax-CUT)
        cover.append([[list(map(str,k)) for k in x],None])
    P.check_cover_partition(cover,[])
    prices=tape["source_ellipses"]
    batches=[(state,SET,prices,rows) for rows in earlier.groups(strong,workers)]
    if weak:
        weak_set=SET|{"GAIN":GAIN,"CUT":CUT}
        batches.extend((state,weak_set,prices,rows) for rows in earlier.groups(weak,workers))
    top=max(map(P.a_row,pool.map(directional_job,batches)))
    if not top<0:
        raise ValueError("Incomplete high-amplitude support")
    print("Fixed .788 stage58 gain",GAIN,"cutoff",CUT,"raw",raw,
          "signed upper",top,"exact high cells",len(cover),flush=True)

def dispatch(stage,tape,pool,workers):
    if tape["stage_index"]==58:
        replay(stage,tape,pool,workers)
    else:
        previous.dispatch(stage,tape,pool,workers)

authenticate=earlier.compiler(predecessor.verify,"<live .788 ten-gain prefix>",{
    earlier.block:"                dispatch(state,tape,pool,workers)",
    'if stage_index==26:\n                state["spectrum"]':
        'if stage_index>=26:\n                state["spectrum"]',
    "        if stage_index==26:\n            raise CheckpointReached":
        "        if stage_index==58:\n            raise CheckpointReached",
    "if consumed!=[record[0] for record in SCOPES]:":"if tuple(consumed)!=STAGES:",
    "high.singleton.stage_limit(28)":"high.singleton.stage_limit(60)",
    "Complete directed .786 prefix through stage26 with relative reserve 1/4000":
        "Complete directed .788 prefix through stage58 at reserve 1/200000",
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
