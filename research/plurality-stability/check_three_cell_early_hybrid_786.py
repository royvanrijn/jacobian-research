"""Verify the exact .786 modal prefix and its stage-26 signed angular gain."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb,ctx

import check_three_cell_finite_repaired_78 as high
import check_three_cell_flat_row_spectral as flat
import check_three_cell_profile_reflected_join_7635 as setup
import check_three_cell_profile_sine_larger_reserve as reserve
import check_three_cell_signed_modal_terminal as terminal
import check_three_cell_signed_spectral_sine_support as signed
from check_three_cell_restricted_profile_rho75 import finite_enclosure
from check_three_cell_signed_modal_terminal import metric, v_at

RATE=Q(393,500)
RESERVE=Q(1,4000)
GAIN=Q(12,5)
DELTA=Q(4,5)
F1=Q(841,500)
FLOOR=Q(3,10)
SCOPES=((6,"3/2",301,39),(11,"9/5",783,46),
        (15,"2",783,46),(20,"11/5",783,46),(26,"12/5",209,19))
RECEIPT=Path(__file__).with_name("three_cell_early_hybrid_786_verification.json.xz")
proof=signed.proof
ex=proof.exact


def prerequisites(stage):
    w,beta,G,tau,S=signed.field_gram(stage)
    if not finite_enclosure(G)[-1]<tau-ex(DELTA):
        raise ValueError("The fixed complementary coercivity failed")
    angular=flat.base.cc10.proof.spent.sharp_moments(len(w))
    r=ex(RATE)
    _,_,_,_,_,candidate,_=flat.flat_parts(r,RATE,RATE,angular,len(w),F1,Q(0))
    if not w[1]<candidate[1]:
        raise ValueError("Underestimated accumulated first angular gain")
    raw=ex(stage["mu_raw_profile_upper"])
    mean=ex(stage["mu_mean_upper"])
    simplex=(arb(2)/3).sqrt()
    if not 0<mean<simplex/2:
        raise ValueError("First mean guard failed")
    q=(arb(4)/3-2*simplex*mean+2*signed.square_enclosure(mean)-3*raw).lower()
    s=(1-q/2).upper()
    if not (0<s<=1 and 2*(signed.square_enclosure((arb.pi()*s.sqrt()/2).sin())/s-1)>ex(FLOOR)):
        raise ValueError("The directed negative angular reserve failed")
    return metric(stage)

def blend_bound(stage, box, num, panels, grid, shared, blend):
    cell=proof.decode_box(box)
    cut=Q(201,1000)
    amax=Q(stage["amplitude_bound"])
    u=[ex((a+b)/2) for a,b in cell[:3]]
    e=sum(signed.square_enclosure(ex((b-a)/2)) for a,b in cell[:3])
    lo,hi=[[ex(c[index]) for c in cell[:3]] for index in (0,1)]
    a0,a1=[ex(cut+x*(amax-cut)) for x in cell[3]]
    v0,v1=[ex(x)*arb.pi()/3 for x in cell[4]]
    vc=(v0+v1)/2
    ac=(a0+a1)/2
    x0=[ac*t for t in v_at(vc)]
    points=[(a,t) for a in (a0,a1) for t in (v0,v1)]
    points.append((a1/((v1-v0)/2).cos(),vc))
    price=list(map(ex,[Q(z,1<<27) for z in num]))
    dual_res,balance,mode,mean,raw,sine=(price[0],price[1:3],price[3:5],price[5:7],price[7],price[8:11])
    if not (dual_res>=0 and raw>=0):
        raise ValueError("Invalid norm or raw moment multiplier")
    rate=ex(RATE)
    lam=rate/(2*arb.pi())
    theta=arb(141)/200
    gamma=lam*theta+ex(blend)
    qeff=(lam*(ex(F1)-(1-theta)*ex(FLOOR))+ex(blend)*ex(GAIN))/gamma
    delta=ex(DELTA)
    (pg,cg),_,U,V=shared
    h=(dual_res*(1+ex(stage["squared_ratio_upper"]))+(U-delta*V)/gamma).upper()
    eta=proof.direction_prices(mode)
    h2=sum(map(signed.square_enclosure,x0))
    caps=[]
    for a,t in points:
        az=[a*b for b in v_at(t)]
        if h<0:
            s2=2*sum(x*y for x,y in zip(x0,az))-h2
        elif h>=0:
            s2=signed.square_enclosure(a)
        else:
            raise ValueError("The quadratic budget straddles sign")
        field=([],arb(0),[[-2*delta/gamma*coord*c for c in list(pg)] for coord in az])
        complete_balance=[p+2*delta/gamma*cg*z for p,z in zip(balance,az)]
        prices=[dual_res+delta/gamma,*complete_balance,*mode,*mean,arb(1),raw,*sine]
        oracle=signed.SignedFieldOracle(stage,rate,panels,grid,field)
        bound=oracle.integral(u,prices,qeff)+e+h*s2+sum(p*a for p,a in zip(eta,az))
        bound+=raw*ex(stage["mu_raw_profile_upper"])
        bound+=sum(max((s*l).upper(),(s*h).upper()) for s,l,h in zip(sine,lo,hi))
        caps.append((bound-arb(9)/4).upper())
    return max(caps)

def proof_pins():
    sources=(Path(__file__),Path(flat.__file__),Path(terminal.__file__),Path(setup.__file__))
    return high.proof_pins() | {p.name:sha256(p.read_bytes()).hexdigest() for p in sources}


def priced_chunk(job):
    stage,boxes=job
    ctx.prec=128
    oracles={}
    rate=ex(RATE)
    cut=Q(201,1000)
    amplitude=Q(stage["amplitude_bound"])
    maximum=arb(0)
    for encoded,dyadic in boxes:
        if len(dyadic)!=7 or any(type(m) is not int for m in dyadic):
            raise ValueError("Invalid inherited dyadic price")
        box=proof.decode_box(encoded)
        box[3]=tuple(cut+x*(amplitude-cut) for x in box[3])
        box[4]=tuple(ex(x)*arb.pi()/3 for x in box[4])
        prices=[arb(m)/(1<<27) for m in dyadic]
        for panels,grid in ((540,64),(760,95),(1500,190)):
            key=(panels,grid)
            if key not in oracles:
                oracles[key]=proof.SupportOracle(stage,rate,panels,grid)
            cap,_=proof.check_box(oracles[key],stage,box,prices,ex(GAIN))
            if cap<arb(9)/4:
                maximum=max(maximum,cap.upper())
                break
        else:
            raise ValueError(f"Unverified inherited priced support: {encoded}")
    return proof.endpoints(maximum)


def blended_chunk(job):
    stage,rows=job
    ctx.prec=128
    maximum=arb(-100)
    with patch.object(signed,"RESERVE",RESERVE):
        common=prerequisites(stage)
        for _,box,dyadic,blend in rows:
            if len(dyadic)!=11 or any(type(p) is not int for p in dyadic):
                raise ValueError("Invalid signed dyadic price")
            t=Q(blend)
            if t not in (Q(1,8),Q(1,2),Q(2)):
                raise ValueError("Invalid angular blend")
            capped=blend_bound(stage,box,dyadic,380,54,common,t)
            if not capped<0:
                capped=blend_bound(stage,box,dyadic,760,95,common,t)
            if not capped<0:
                raise ValueError("An exact signed-angular blend missed zero")
            maximum=max(maximum,capped.upper())
    return proof.endpoints(maximum)


def hybrid(stage, tape, pool, workers):
    if (tape["rho"],tape["reserve"],tape["stage_index"],tape["gain"],tape["low_a"])!=(
        "393/500","1/4000",26,"12/5","201/1000"):
        raise ValueError("Changed hybrid branch scope")
    priced,analytic=tape["cover"]["passed"],tape["cover"]["rejected"]
    blends=tape["blend_cover"]
    if (len(priced),len(analytic),len(blends))!=(209,19,37):
        raise ValueError("Changed rational outer-cover counts")
    proof.check_cover_partition(priced+[[box,d] for _,box,d,_ in blends],analytic)
    cut=Q(201,1000)
    raw=high.singleton.resolvent.low_branch(stage,ex(Q(17,4)),ex(RATE),cut,GAIN)
    if not raw<ex(Q(142799,1000000)):
        raise ValueError("Changed low amplitude domain")
    with patch.multiple(signed,GAIN=GAIN,CUT=cut):
        signed.check_analytic(stage,analytic)

    def partition(rows):
        step=(len(rows)+workers-1)//workers
        return [(stage,rows[i:i+step]) for i in range(0,len(rows),step)]

    usual=max(map(proof.a_row,pool.map(priced_chunk,partition(priced))))
    negative=max(map(proof.a_row,pool.map(blended_chunk,partition(blends))))
    if not (usual<arb(9)/4 and negative<0):
        raise ValueError("Incomplete strict hybrid support")
    print("Fixed .786 stage26 gain 12/5, low-amplitude raw <=",raw,
          "209 prices <=",usual,"19 analytic boxes, 37 blended prices <=",negative,flush=True)


class CheckpointReached(Exception):
    pass


def verify(records, workers):
    mean_cap=high.mean_cap
    interval=high.interval
    phase=proof.phase
    table={row["stage_index"]:row for row in records}
    activations=[]
    hook=mean_cap.hook(phase.extracted,0,activations)
    stage_index=-1
    retained=Q(0)
    captured={}
    consumed=[]

    class TrialBank(phase.proof.TiltMeanBank):
        def prepare(self,row,roots,coefficients,tt,uu,ww,image,norm,delta,excess,residual,tail):
            super().prepare(row,roots,coefficients,tt,uu,ww,image,norm,delta,excess,residual,tail)
            ep=proof.endpoints
            center=sum(a*b for a,b in zip(coefficients,uu,strict=True))/ww
            captured["bank"]={"row":list(map(ep,row)),"coefficients":list(map(ep,coefficients)),
                "center":ep(center),"norm":ep(norm),"delta":ep(delta),"excess":ep(excess),
                "residual":ep(residual),"tail":ep(tail),"mean_coefficient":ep(self.first_mean_coefficient)}
            captured["spectrum"]={"mode_weights":[ep(r*r) for r in roots],"tail":ep(tail),
                "tt":list(map(ep,tt)),"uu":list(map(ep,uu)),"ww":ep(ww),
                "image":[ep(image[j,0]) for j in range(len(roots))]}

    def extract(stage):
        nonlocal stage_index,retained
        stage_index+=1
        if stage_index in table:
            tape=table[stage_index]
            state={key:stage[key] for key in interval.STATE_FIELDS} | {"bank":captured["bank"]}
            if stage_index==26:
                state["spectrum"]=captured["spectrum"]
            if state!=tape["stage"]:
                raise ValueError(f"Stage {stage_index} did not match the live modal ellipsoid")
            before=ctx.prec
            try:
                ctx.prec=128
                if stage_index==26:
                    hybrid(state,tape,pool,workers)
                else:
                    cap,priced,analytic,_=high.singleton.check_parallel(pool,workers,ex(RATE),state,tape)
                    if not (cap<2.25 and (priced,analytic)==SCOPES[len(consumed)][2:]):
                        raise ValueError("Unverified exact ordinary stage")
                    print("Fixed .786 stage",stage_index,"gain",tape["gain"],"upper",cap,flush=True)
            finally:
                ctx.prec=before
            new=Q(tape["gain"])
            if not new>retained:
                raise ValueError("Nonincreasing fixed gain")
            consumed.append(stage_index)
            retained=new

        claim=(str(Q.from_float(stage["mu_raw_profile_upper"])),
               str(Q.from_float(stage["mu_mean_upper"])),str(retained))
        mixed=phase.proof.mixed
        with patch.object(mixed,"CLAIMS",mixed.CLAIMS+(claim,)):
            result=hook(stage)
        if stage_index==26:
            raise CheckpointReached
        return result

    trials=tuple(Q(n,50) for n in range(169,59,-1))
    with (patch.object(high.singleton,"RATE",RATE),
          patch.object(reserve,"RESERVE",RESERVE),reserve.relative_reserve(),
          patch.object(signed,"RESERVE",RESERVE),
          patch.object(mean_cap,"TRIAL_GAINS",trials),
          patch.dict(interval.polynomial.reprice.__globals__,extracted=extract,TiltMeanBank=TrialBank),
          patch.object(proof.SHIFTED,"clipping_cap",setup.skip_optional_shift),
          high.singleton.stage_limit(28),
          ProcessPoolExecutor(max_workers=workers) as pool):
        mean_cap.floor.certify_pointwise()
        mean_cap.floor.certify_gains()
        interval.polynomial.polynomial.main()
        try:
            interval.polynomial.certify_slab(RATE,RATE)
        except CheckpointReached:
            if consumed!=[record[0] for record in SCOPES]:
                raise ValueError("The live prefix skipped a verified gain")
            print("Complete directed .786 prefix through stage26 with relative reserve 1/4000",flush=True)
            return
    raise ValueError("No matching fixed checkpoint reached")


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=3)
    parser.add_argument("--receipt",type=Path,default=RECEIPT)
    args=parser.parse_args()
    if args.workers<1:
        parser.error("Choose at least one support worker")
    tape=json.loads(lzma.decompress(args.receipt.read_bytes()))
    if tape["source_sha256"]!=proof_pins() or tape["scope"]!=[str(RATE),str(RESERVE),26]:
        raise ValueError("The fixed checkpoint sources or reserve changed")
    observed=[(r["stage_index"],r["gain"],len(r["cover"]["passed"]),len(r["cover"]["rejected"]))
             for r in tape["records"]]
    if observed!=list(SCOPES):
        raise ValueError("The fixed early support sequence differs")
    ctx.prec=128
    verify(tape["records"],args.workers)


if __name__=="__main__":
    main()
