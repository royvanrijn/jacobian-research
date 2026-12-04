
"""Replay the stage-66 raw-conditioned carried-angular comparison through amplitude 3/40."""
import argparse
import json
import lzma
from pathlib import Path
from fractions import Fraction as Q
from unittest.mock import patch
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from flint import arb,arb_poly,ctx
import check_three_cell_stage66_carried_angular as c

SCOPE = ["197/250", "1/200000", 66, "0", "127/2000", "3/40"]
RAW_MAX = Q(47, 25)
MARGIN = Q(12, 100000)
RECEIPT = Path(__file__).with_name("three_cell_stage66_raw_binned_angular_verification.json")
BASE_SHA256 = "c43d9508f004a121f451180b17542ad4d818d0fdcb4005b1e0170c787f1693c2"

def proof_pins():
    sources = (Path(__file__), Path(c.__file__), c.RECEIPT)
    return {path.name: sha256(path.read_bytes()).hexdigest() for path in sources}

def prepare(stage):
    eps=Q(0)
    P=c.mode.proof
    ex=P.exact
    sq=c.mode.signed.square_enclosure
    rho=ex(c.RATE)
    tau_theta,xi=c.previous.theta,c.previous.xi
    raw_cost=ex(c.F1)+11*tau_theta/4+2*(1-tau_theta)+27*xi/16
    mean_cost=ex(c.F1)+5*tau_theta/4+2*(1-tau_theta)-27*xi/16
    delta=arb(7)/8
    with patch.object(c.mode.signed,"RESERVE",eps):
        ws,beta,G,tau,S=c.mode.signed.field_gram(stage)
        if not c.finite_enclosure(G)[-1]<tau-delta:
            raise ValueError("Spectral coercivity")
        (pg,center),(pf,cf),U,_=c.mode.metric(stage)
        angular=c.mode.flat.base.cc10.proof.spent.sharp_moments(len(ws))
        _,_,_,_,_,part,_=c.mode.flat.flat_parts(rho,c.RATE,c.RATE,angular,len(ws),c.F1,Q(0))
        assert ws[1]<part[1]
    c.verify_ap_cap()
    if not (rho>arb(59)/78 and Q(59,78)>2*c.joint.BETA
            and 11*(Q(59,78)-2*c.joint.BETA)>c.joint.ALPHA+4*c.joint.CHI):
        raise ValueError("Nonpositive cubic budget after the joint tilt correction")
    second=c.tilt_two_resolvent(rho,stage,arb(3),reserve=ex(eps),panels=1400)
    assert second[3]>0
    fee=(sq(rho)*second[0].upper()/(32*arb.pi()**2)).upper()
    U+=fee
    raw,*_=c.full_resolvent(rho,stage,arb(7)/2,reserve=ex(eps),panels=1400)
    assert raw<ex(Q(47,25))
    validate=P.phase.base.rescale(c.previous.validate_shape,"<zero-reserve raw-binned shape>",
                                {"floor=arb(6)":"floor=arb(61)/10"})
    C=arb(25)
    validate.__globals__.update(C=C,MEAN=mean_cost)
    floor,a2,a3,a4=validate()
    rows=arb_poly(list(map(P.a_row,stage["bank"]["row"])))
    ww=P.a_row(stage["spectrum"]["ww"])
    return ex,sq,rho,delta,raw_cost,pg,center,pf,cf,U,C,floor,a2,a3,a4,rows,ww

def compare(data, amplitude_lo, amplitude_hi, panels, bins):
    ex,sq,rho,delta,raw_cost,pg,center,pf,cf,U,C,floor,a2,a3,a4,rows,ww=data
    A=ex(amplitude_hi)
    cap=(arb(2)/3).sqrt().upper()/ex(amplitude_lo)
    alpha=rho/(2*arb.pi())
    prefactor=alpha*8/arb.pi().sqrt()
    rowspec=[]
    for low,high,lam0,bet0,raw0 in bins:
        lam,bet,raw=map(ex,(lam0,bet0,raw0))
        target=U+(sq(lam)+ww*sq(bet))/delta
        ql,qh=map(ex,(low,high))
        carry=alpha*min((raw*ql-C*sq(A)*sq(ql)).lower(),(raw*qh-C*sq(A)*sq(qh)).lower())
        rowspec.append((low,high,(lam0,bet0,raw0),pg+(lam/delta)*pf,center+lam*cf/delta-bet/delta,
                        raw_cost+raw,target,carry))
    charges=[arb(0) for _ in rowspec]
    dt=arb(6)/panels
    rho2=sq(rho)
    for j in range(panels):
        y=(j*dt).union((j+1)*dt)
        y2=sq(y)
        polynomial=rows(y)
        assert polynomial>0
        exp=(-rho2*y2).exp()
        density_scale=8*((2*rho2-1)*y2).exp()/polynomial
        weight=y*polynomial*exp/4
        radial=(prefactor/polynomial).lower()
        for i,(_,_,_,local_pg,local_center,budget,_,_) in enumerate(rowspec):
            score=local_pg(y)*exp-local_center
            density=max(arb(0),(sq(score)*density_scale).lower())
            field_min=(abs(score).lower()/weight.upper()).lower()
            field_max=(abs(score).upper()/weight.lower()).upper() if weight.lower()>0 else None
            top=min(arb(2),(cap/field_min).upper()) if field_min>0 else arb(2)
            effect=(A*field_max).upper() if field_max is not None else None
            lower=c.clipped_lower(delta,floor,a2,a3,a4,budget,radial,effect,top)
            charges[i]+=density*lower*dt
    report=[]
    for (lo,hi,prices,local_pg,local_center,budget,target,carry),charge in zip(rowspec,charges,strict=True):
        base=(charge+carry-target).lower()
        bonus=arb(0)
        if not base>arb("0.001"):
            bonus=c.angular_bonus(delta,floor,a2,a3,a4,budget,A,cap,local_pg,local_center,rows,rho)
        margin=(base+bonus).lower()
        if not margin>ex(MARGIN):
            raise ValueError(f"Uncovered amplitude/raw bin {amplitude_lo,amplitude_hi,lo,hi}: {margin}")
        report.append(margin)
    return min(report)

def replay(state, tape):
    ctx.prec=128
    data=prepare(state)
    edge=Q(SCOPE[4])
    margins=[]
    for left,right,rows in tape["cover"]:
        amplitude_lo,amplitude_hi=Q(left),Q(right)
        if amplitude_lo!=edge or not amplitude_lo<amplitude_hi:
            raise ValueError("Incomplete amplitude cover")
        edge=amplitude_hi
        raw_edge=Q(0)
        groups={}
        for lo,hi,modal,balance,price,panels in rows:
            lo,hi,modal,balance,price=map(Q,(lo,hi,modal,balance,price))
            if lo!=raw_edge or not lo<hi or panels not in (8000,30000):
                raise ValueError("Incomplete raw-ratio cover")
            raw_edge=hi
            groups.setdefault(panels,[]).append((lo,hi,modal,balance,price))
        if raw_edge!=RAW_MAX:
            raise ValueError("Changed raw-ratio ceiling")
        margin=min(compare(data,amplitude_lo,amplitude_hi,panels,bins)
                   for panels,bins in groups.items())
        margins.append(margin)
        print("Stage66 raw-conditioned amplitude",left,right,
              "raw bins",len(rows),"margin",margin,flush=True)
    if edge!=Q(SCOPE[5]) or not margins:
        raise ValueError("Incomplete final amplitude cover")
    print("Completed stage66 raw-conditioned comparison",min(margins),flush=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=3)
    parser.add_argument("--fixed-late-only",action="store_true")
    args=parser.parse_args()
    if args.workers<1:
        parser.error("Choose at least one support worker")
    tape=json.loads(RECEIPT.read_bytes())
    if tape["scope"]!=SCOPE or tape["pins"]!=proof_pins():
        raise ValueError("Changed raw-conditioned receipt or proof sources")
    base_bytes=c.RECEIPT.read_bytes()
    if sha256(base_bytes).hexdigest()!=BASE_SHA256:
        raise ValueError("Changed authenticated stage-66 fixture")
    base=json.loads(lzma.decompress(base_bytes))
    if (base["source_sha256"]!=c.proof_pins()
            or base["scope"]!=SCOPE[:5]
            or base["prices"]!=[str(c.MODAL_PRICE),str(c.BALANCE_PRICE)]):
        raise ValueError("Changed pinned stage-66 comparison")
    ctx.prec=128
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        c.angular_replay.verify_joint_angular(pool)
    if args.fixed_late_only:
        replay(base["stage"],tape)
    else:
        prefix=json.loads(lzma.decompress(c.lineage.RECEIPT.read_bytes()))
        records=prefix["records"]
        if (prefix["source_sha256"]!=c.lineage.proof_pins()
                or tuple(row["stage_index"] for row in records)!=c.lineage.STAGES
                or tuple(Q(row["gain"]) for row in records)!=c.lineage.GAINS):
            raise ValueError("Changed live prefix")

        def compare_live(state):
            c.replay(state)
            replay(state,tape)

        with patch.dict(c.authenticate.__globals__,FIXTURE=base["stage"],replay=compare_live):
            c.authenticate(records,args.workers)

if __name__=="__main__":
    main()
