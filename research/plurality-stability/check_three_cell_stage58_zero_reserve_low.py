"""Direct zero-terminal-reserve low-amplitude go/no-go at an authenticated live state."""
from fractions import Fraction as Q
import json
from pathlib import Path
import sys
from unittest.mock import patch
from flint import arb,arb_poly,ctx
import check_three_cell_stage112_shaped_terminal as previous
import check_three_cell_stage88_directional_786 as mode
import check_three_cell_joint_shaped_additive_extraction as joint
from three_cell_stage112_tilt2_modulus import tilt_two_resolvent, verify_ap_cap
from three_cell_sine_full_resolvent import full_resolvent
from check_three_cell_restricted_profile_rho75 import finite_enclosure

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import lzma

import check_three_cell_stage50_directional_788 as lineage
import check_three_cell_stage180_terminal_786 as angular_replay

RATE=Q(197,250)
LINEAGE_RESERVE=Q(1,200000)
F1=Q(243051,100000)
TARGET=Q(31,1000)
STAGE=58
MODAL_PRICE=Q(197,1000)
BALANCE_PRICE=Q(-29,500)
GAP=Q(34,100000)
RECEIPT=Path(__file__).with_name("three_cell_stage58_zero_reserve_low_verification.json.xz")

def proof_pins():
    sources=(Path(__file__),lineage.RECEIPT,Path(previous.__file__),Path(joint.__file__),
             joint.RECEIPT,Path(tilt_two_resolvent.__code__.co_filename),
             Path(full_resolvent.__code__.co_filename),Path(angular_replay.__file__))
    return lineage.proof_pins() | {path.name:sha256(path.read_bytes()).hexdigest() for path in sources}

def replay(stage):
    ctx.prec=128
    epsilon=Q(0)
    P=mode.proof
    ex=P.exact
    sq=mode.signed.square_enclosure
    rr=ex(RATE)
    f1=F1
    tau_theta,xi=previous.theta,previous.xi
    raw_cost=ex(f1)+11*tau_theta/4+2*(1-tau_theta)+27*xi/16
    mean_cost=ex(f1)+5*tau_theta/4+2*(1-tau_theta)-27*xi/16
    with patch.object(mode.signed,"RESERVE",epsilon):
        ws,beta,G,tau,S=mode.signed.field_gram(stage)
        ds=(tau-finite_enclosure(G)[-1]).lower()
        delta=arb(int((1000*ds).floor().unique_fmpz())-2)/1000
        (pg,center),(pf,cf),U,V=mode.metric(stage)
        angular=mode.flat.base.cc10.proof.spent.sharp_moments(len(ws))
        _,_,_,_,_,part,_=mode.flat.flat_parts(rr,RATE,RATE,angular,len(ws),f1,Q(0))
        assert ws[1]<part[1]
    price=ex(MODAL_PRICE)
    pg+=price/delta*pf
    center+=price/delta*cf
    balance=ex(BALANCE_PRICE)
    ww=P.a_row(stage["spectrum"]["ww"])
    center-=balance/delta
    verify_ap_cap()
    if not (rr>arb(59)/78 and Q(59,78)>2*joint.BETA
            and 11*(Q(59,78)-2*joint.BETA)>joint.ALPHA+4*joint.CHI):
        raise ValueError("Nonpositive cubic budget after the joint tilt correction")
    second=tilt_two_resolvent(rr,stage,arb(3),reserve=ex(epsilon),panels=1400)
    assert second[3]>0
    fee=(sq(rr)*second[0].upper()/(32*arb.pi()**2)).upper()
    U+=fee+(sq(price)+ww*sq(balance))/delta
    raw,*_=full_resolvent(rr,stage,arb(7)/2,reserve=ex(epsilon),panels=1400)
    validate=P.phase.base.rescale(previous.validate_shape,"<zero-reserve terminal shape>",{
        "floor=arb(6)":"floor=arb(61)/10",
    })
    C=arb(28)
    validate.__globals__.update(C=C,MEAN=mean_cost)
    floor,a2,a3,a4=validate()
    print("Zero-reserve terminal diagnostics",STAGE,"U",U.upper(),"delta",delta,
          "raw",raw.upper(),"AP fee",fee,"modal price",price,"balance price",balance,flush=True)
    rows=arb_poly(list(map(P.a_row,stage["bank"]["row"])))
    rr2=sq(rr)
    pi=arb.pi()
    f=rr/(2*pi)*8/pi.sqrt()
    points=6000
    step=arb(6)/points
    N=192
    etas=[arb(j)/(N//2) for j in range(N+1)]
    eta2=list(map(sq,etas))
    cuts=[TARGET]
    charges=[arb(0) for _ in cuts]
    for j in range(points):
        y=(j*step).union((j+1)*step)
        y2=sq(y)
        d=rows(y)
        assert d>0
        gs=pg(y)*(-rr2*y2).exp()-center
        density=(8*sq(gs)*((2*rr2-1)*y2).exp()/d).lower()
        density=max(arb(0),density)
        weight=(y*d*(-rr2*y2).exp()/4).lower()
        radial=(f/d).lower()
        for i,c in enumerate(cuts):
            v=ex(c)
            cost=raw_cost+C*raw.upper()*sq(v)
            if c==0:
                s=(radial*(a2-cost)).lower()
                assert s>0
                lower=(delta*s/(delta+s)).lower()
            else:
                assert floor>cost
                lower=delta
                ratio=(v*abs(gs).upper()/weight).upper() if weight>0 else None
                for k in range(N):
                    z=min((arb(2)/3).sqrt().upper(),(ratio*etas[k+1]).upper()) if ratio is not None else (arb(2)/3).sqrt().upper()
                    shape=max(floor,(a2-a3*z-a4*sq(z)).lower())
                    s=(radial*(shape-cost)).lower()
                    assert s>0
                    t=delta/(delta+s)
                    if t<etas[k]:
                        charge=delta*sq(etas[k]-1)+s*eta2[k]
                    elif t>etas[k+1]:
                        charge=delta*sq(etas[k+1]-1)+s*eta2[k+1]
                    else:
                        charge=delta*s/(delta+s)
                    lower=min(lower,charge.lower())
            charges[i]+=density*lower*step
    lower=(charges[0]-U).lower()
    if not lower>ex(GAP):
        raise ValueError(f"Unverified stage58 zero-reserve terminal low branch: {lower}")
    print("Fixed .788 stage58 zero-reserve low cutoff",TARGET,"margin",lower,flush=True)

earlier=lineage.earlier
predecessor=lineage.predecessor
P=lineage.P
authenticate=earlier.compiler(predecessor.verify,"<live .788 stage58 low threshold>",{
    earlier.block:"                dispatch(state,tape,pool,workers)",
    'if stage_index==26:\n                state["spectrum"]':
        'if stage_index>=26:\n                state["spectrum"]',
    "        if stage_index==26:\n            raise CheckpointReached":
        """        if stage_index==58:
            state={key:stage[key] for key in interval.STATE_FIELDS} | {
                "bank":captured["bank"],"spectrum":captured["spectrum"]}
            if state!=FIXTURE:
                raise ValueError("The live stage58 state changed")
            replay(state)
            raise CheckpointReached""",
    "if consumed!=[record[0] for record in SCOPES]:":"if tuple(consumed)!=STAGES:",
    "high.singleton.stage_limit(28)":"high.singleton.stage_limit(60)",
    "Complete directed .786 prefix through stage26 with relative reserve 1/4000":
        "Complete directed .788 stage58 zero-reserve low comparison",
})
authenticate.__globals__.update(RATE=RATE,RESERVE=LINEAGE_RESERVE,STAGES=lineage.STAGES,
                               dispatch=lineage.dispatch,replay=replay)

def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=3)
    parser.add_argument("--fixed-late-only",action="store_true")
    args=parser.parse_args()
    if args.workers<1:
        parser.error("Choose at least one support worker")
    tape=json.loads(lzma.decompress(RECEIPT.read_bytes()))
    if (tape["source_sha256"]!=proof_pins()
            or tape["scope"]!=[str(RATE),str(LINEAGE_RESERVE),STAGE,"0",str(TARGET)]
            or tape["prices"]!=[str(MODAL_PRICE),str(BALANCE_PRICE)]):
        raise ValueError("Changed exact proof sources or scope")
    ctx.prec=128
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        angular_replay.verify_joint_angular(pool)
    if args.fixed_late_only:
        replay(tape["stage"])
    else:
        prefix=json.loads(lzma.decompress(lineage.RECEIPT.read_bytes()))
        if prefix["source_sha256"]!=lineage.proof_pins():
            raise ValueError("Changed exact preceding nine-gain receipt")
        records=prefix["records"]
        if (tuple(row["stage_index"] for row in records)!=lineage.STAGES
                or tuple(Q(row["gain"]) for row in records)!=lineage.GAINS):
            raise ValueError("Changed exact .788 gain sequence")
        authenticate.__globals__["FIXTURE"]=tape["stage"]
        authenticate(records,args.workers)

if __name__=="__main__":
    main()
