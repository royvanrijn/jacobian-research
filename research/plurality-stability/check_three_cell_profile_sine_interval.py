"""Replay priced-sine and polynomial second-tilt proofs on exact closed slabs."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch
import json
import lzma

from flint import arb,ctx
import check_three_cell_profile_sine as proof
import check_three_cell_polynomial_tilt_extension as polynomial

def check_state(rate,state,tape):
    precision=ctx.prec
    try:
        ctx.prec=128
        return _check(rate,state,tape)
    finally:
        ctx.prec=precision


def _check(rate,stage,tape):
    q=proof.exact(tape["gain"])
    low_raw=Fraction(tape["low_raw"])
    low_a=Fraction(tape["low_a"])
    upper_a=Fraction(stage["amplitude_bound"])
    if not 0<low_a<upper_a or not q>0:
        raise ValueError("Invalid support root")
    priced=tape["cover"]["passed"]
    analytic=tape["cover"]["rejected"]
    proof.check_cover_partition(priced,analytic)
    row0=proof.a_row(stage["bank"]["row"][0])
    ratio=8/(arb.pi().sqrt()*row0)
    tail_ratio=(2/arb.pi().sqrt())*10*(-100*rate**2).exp()/(arb(11)/25)
    if not (tail_ratio<=ratio and all(proof.a_row(v)>0 for v in stage["bank"]["row"])):
        raise ValueError("The ratio bound or the positive comparison row failed")
    raw_low=(ratio*(1+proof.exact(stage["squared_ratio_upper"]))*proof.exact(low_a)**2).upper()
    low_stage=dict(stage)
    if low_raw==0:
        small_mean=(proof.exact(low_a)*proof.a_row(stage["bank"]["mean_coefficient"])).upper()
        low_stage["mu_mean_upper"]=min(stage["mu_mean_upper"],proof.phase.base.central.upper_float(small_mean))
        small_raw=raw_low
    else:
        if not raw_low<=proof.exact(low_raw):
            raise ValueError("Small amplitude raw bound exceeds the unconditional low-raw branch")
        small_raw=proof.exact(low_raw)
    low_stage["mu_raw_profile_upper"]=proof.phase.base.central.upper_float(small_raw)
    if not proof.phase.parabolic_gain(low_stage)>=q:
        raise ValueError("The low-amplitude branch does not verify")

    if not 9*(arb(3).sqrt()/2-arb.pi()/6)>3:
        raise ValueError("The centered sine tangent lacks the claimed curvature")
    for raw in analytic:
        rectangle=proof.decode_box(raw)
        lo=[a for a,_ in rectangle[:3]]
        hi=[b for _,b in rectangle[:3]]
        raw_bound=min(proof.exact(stage["mu_raw_profile_upper"]).upper(),
                      proof.exact(Fraction(2,3)-sum(lo)/4).upper(),
                      proof.exact(Fraction(2,3)-max(lo)/2).upper(),
                      ((3*arb(3).sqrt()/2-proof.exact(sum(lo)))/3).upper())
        if not (raw_bound<proof.exact(low_raw) or
                proof.exact(sum(v*v for v in hi))+(arb(11)/4+q)*raw_bound<arb(9)/4):
            raise ValueError("Unverified analytic box")

    coarse=proof.SupportOracle(stage,rate,tape["panels"],tape["grid"])
    fine=None
    verified=arb(0)
    refined=[]
    for j,(encoded,witness) in enumerate(priced):
        if len(witness)!=7 or not all(type(v) is int for v in witness):
            raise ValueError("Invalid dyadic price witness")
        box=proof.decode_box(encoded)
        box[3]=tuple(low_a+u*(upper_a-low_a) for u in box[3])
        box[4]=tuple(proof.exact(v)*arb.pi()/3 for v in box[4])
        prices=[arb(v)/(1<<27) for v in witness]
        value,error=proof.check_box(coarse,stage,box,prices,q)
        if not value<arb(9)/4:
            if fine is None:
                fine=proof.SupportOracle(stage,rate,760,95)
            value,error=proof.check_box(fine,stage,box,prices,q)
            refined.append(j)
        if not value<arb(9)/4:
            raise ValueError(f"Unverified priced leaf {j}: {value}; error {error}")
        verified=max(verified,value.upper())
    return float(verified),len(priced),len(analytic),refined

STATE_FIELDS=proof.STATE_KEYS
RECEIPT=Path(__file__).with_name("three_cell_profile_sine_interval_verification.json.xz")


def proof_pins():
    path=Path(__file__)
    return polynomial.pins() | proof.pins() | {path.name:sha256(path.read_bytes()).hexdigest()}


def cover_intervals(slabs):
    intervals=[]
    for slab in slabs:
        left,right=map(Fraction,slab["comparison"]["rho"])
        if not Fraction(7,10)<=left<right<=Fraction(9,10):
            raise ValueError("Invalid closed correlation slab")
        intervals.append((left,right))
    intervals.sort()
    covered=[]
    for left,right in intervals:
        if covered and left<=covered[-1][1]:
            covered[-1]=(covered[-1][0],max(right,covered[-1][1]))
        else:
            covered.append((left,right))
    return [list(map(str,ab)) for ab in covered]


def replay_slab(record):
    comparison=record["comparison"]
    left,right=map(Fraction,comparison["rho"])
    original_precision=ctx.prec
    try:
        ctx.prec=128
        rate=proof.exact(left).union(proof.exact(right))
    finally:
        ctx.prec=original_precision
    supports={row["stage_index"]:row for row in record["checks"]}
    if not supports or len(supports)!=len(record["checks"]):
        raise ValueError("Missing or repeated support activation")
    captured={}
    consumed=set()
    stage_index=-1
    retained=Fraction(0)
    phase=proof.phase

    class TrialBank(phase.proof.TiltMeanBank):
        def prepare(self,row,roots,coefficients,tt,uu,ww,image,norm,delta,excess,residual,tail):
            super().prepare(row,roots,coefficients,tt,uu,ww,image,norm,delta,excess,residual,tail)
            center=sum(a*b for a,b in zip(coefficients,uu,strict=True))/ww
            ep=proof.endpoints
            captured["bank"]=dict(row=list(map(ep,row)),coefficients=list(map(ep,coefficients)),
                                  center=ep(center),norm=ep(norm),delta=ep(delta),excess=ep(excess),
                                  residual=ep(residual),tail=ep(tail),
                                  mean_coefficient=ep(self.first_mean_coefficient))

    def extract(stage):
        nonlocal stage_index,retained
        stage_index+=1
        if stage_index in supports:
            support=supports[stage_index]
            state={key:stage[key] for key in STATE_FIELDS} | {"bank":captured["bank"]}
            if state!=support["stage"]:
                raise ValueError("The fixed support does not match the live modal ellipsoid")
            actual=check_state(rate,state,support)
            if list(actual)!=support["result"]:
                raise ValueError(f"The support receipt differs at stage {stage_index}: {actual}, expected {support['result']}")
            gain=Fraction(support["gain"])
            if not gain>retained:
                raise ValueError("A support activation must strictly improve the retained gain")
            consumed.add(stage_index)
            retained=gain
        claim=(str(Fraction.from_float(stage["mu_raw_profile_upper"])),
               str(Fraction.from_float(stage["mu_mean_upper"])),str(retained))
        mixed=phase.proof.mixed
        with patch.object(mixed,"CLAIMS",mixed.CLAIMS+(claim,)):
            return phase.extracted(stage)

    def skip_optional_shift(data,direction,bins,slope,incumbent):
        return incumbent

    with (patch.dict(polynomial.reprice.__globals__,extracted=extract,TiltMeanBank=TrialBank),
          patch.object(proof.SHIFTED,"clipping_cap",skip_optional_shift)):
        result=polynomial.certify_slab(left,right,comparison["stages"],
                                     comparison["ellipsoid_fields"],
                                     use_tilt_means=comparison["joint_tilted_means"])
    if result!=comparison or consumed!=set(supports):
        raise ValueError("The full fixed interval comparison does not replay")
    return dict(rho=comparison["rho"],norm=comparison["total_upper"],
                stages=len(comparison["stages"]),support_stages=sorted(consumed))


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--receipt",type=Path,default=RECEIPT)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    record=json.loads(lzma.decompress(args.receipt.read_bytes()))
    if record["source_sha256"]!=proof_pins():
        raise ValueError("Pinned proof files changed")
    if not record["slabs"] or record["coverage"]!=cover_intervals(record["slabs"]):
        raise ValueError("The proof slabs miss part of the declared coverage")
    polynomial.polynomial.main()
    if args.workers==1:
        result=list(map(replay_slab,record["slabs"]))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            result=list(pool.map(replay_slab,record["slabs"]))
    print(json.dumps({"coverage":record["coverage"],"results":result},indent=2))


if __name__=="__main__":
    main()
