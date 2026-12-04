"""Verify corrected residual and amplitude support at .786 stage 88."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import lzma
from unittest.mock import patch
from fractions import Fraction as Q
import json
from pathlib import Path
import numpy as np

import check_three_cell_stage47_hybrid_786 as stage47
import check_three_cell_stage80_directional_786 as stage80
from three_cell_sine_full_resolvent import full_resolvent
from check_three_cell_full_tilted_residual_metric import verify_low_amplitude
from flint import arb,arb_mat,ctx
import check_three_cell_signed_spectral_sine_support as signed
from check_three_cell_restricted_profile_rho75 import finite_enclosure
from check_three_cell_signed_modal_terminal import metric, v_at
import check_three_cell_flat_row_spectral as flat

RECEIPT=Path(__file__).with_name("three_cell_stage88_directional_786_verification.json.xz")
RATE=Q(393,500)
RESERVE=Q(1,4000)
GAIN=Q(169,50)
F1=Q(267941,100000)
FLOOR=Q(107,100)
DELTA=Q(1783,2000)
CUT=Q(19,250)
proof=signed.proof
ex=proof.exact

def local_raw_cap(stage, cell, floor, modulus, amplitude_cut):
    # FM2 and p_i(1-p_i)=sum_{j != i} p_i p_j.
    sine_lower=[edge[0] for edge in cell[:3]]
    raw=ex(min(Q(stage["mu_raw_profile_upper"]),
               Q(2,3)-sum(sine_lower)/4,
               Q(2,3)-max(sine_lower)/2)).upper()
    mean=ex(stage["mu_mean_upper"]).upper()
    if amplitude_cut:
        amplitude=CUT+cell[3][1]*(Q(stage["amplitude_bound"])-CUT)
        raw=min(raw,(modulus*signed.square_enclosure(ex(amplitude))).upper())
        mean=min(mean,(proof.a_row(stage["bank"]["mean_coefficient"])*ex(amplitude)).upper())
    if not 0<=raw<=arb(2)/3:
        raise ValueError("Invalid local raw moment cap")
    simplex=(arb(2)/3).sqrt()
    if not 0<mean<simplex/2:
        raise ValueError("First mean guard failed")
    q=(arb(4)/3-2*simplex*mean+2*signed.square_enclosure(mean)-3*raw).lower()
    s=(1-q/2).upper()
    if not (0<s<=1 and 2*(signed.square_enclosure((arb.pi()*s.sqrt()/2).sin())/s-1)>ex(floor)):
        raise ValueError("The conditioned negative angular reserve failed")
    angle=arb.pi()*s.sqrt()/2
    derivative=(signed.square_enclosure(angle.sin())-angle*(2*angle).sin()/2)/signed.square_enclosure(s)
    multiplier=max(arb(1),derivative.lower())
    return raw,mean,multiplier

def negative_shape(size, cap):
    displacement=(size.nonnegative_part().sqrt()-cap).nonnegative_part()
    return (arb(2)/3-size).nonnegative_part()*signed.square_enclosure(displacement)

shape_integral=proof.phase.base.rescale(signed.SignedFieldOracle.integral,"<pointwise negative sine remainder>",{
    "def integral(self, center, prices, q):":"def integral(self, center, prices, q, scale, cap):",
    "+raw_factor*size-2*mean_factor*dot(mean, z))":
        "+raw_factor*size-2*mean_factor*dot(mean, z)-scale*negative_shape(size, cap))",
    "2*residual_price*self.weight_mass)/(3*self.grid**2)":
        "2*residual_price*self.weight_mass+4*scale/3)/(3*self.grid**2)",
})
shape_integral.__globals__["negative_shape"]=negative_shape

def prerequisites(stage):
    w,beta,G,tau,S=signed.field_gram(stage)
    gap=(tau-ex(DELTA)-finite_enclosure(G)[-1]).lower()
    if not gap>0:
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
    x=S.solve(beta)
    small=arb_mat(S)
    for i in range(len(w)):
        small[i,i]-=ex(DELTA)
    # Store only proposals from floating inversion. Each charge is
    # proved by a checked residual in the fixed exact metric.
    midpoint=np.array([[float(small[i,j].mid()) for j in range(len(w))]
                       for i in range(len(w))])
    return metric(stage),w,G,small,tau*x,tau,gap,midpoint

def blend_bound(stage, box, num, panels, grid, shared, blend, floor, probe, modulus, amplitude_cut):
    cell=proof.decode_box(box)
    raw_cap,local_mean,derivative=local_raw_cap(stage,cell,floor,modulus,amplitude_cut)
    cut=CUT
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
    if not (blend>=0 and dual_res>=0 and raw>=0):
        raise ValueError("Invalid norm or raw moment multiplier")
    rate=ex(RATE)
    lam=rate/(2*arb.pi())
    theta=arb(141)/200
    gamma=lam*theta+ex(blend)
    qeff=(lam*(ex(F1)-(1-theta)*ex(floor))+ex(blend)*ex(GAIN))/gamma
    delta=ex(DELTA)
    core, weights, gram, shifted, center, tau, gap, midpoint = shared
    (pg,cg),_,U,V=core
    probe_poly=[[arb(0)]*len(pg) for _ in range(3)]
    probe_mean=[arb(0)]*3
    probe_constant=arb(0)
    if probe is not None:
        if len(probe)!=len(weights) or any(len(row)!=2 or any(type(a) is not int for a in row)
                                         for row in probe):
            raise ValueError("Invalid modal residual probe")
        coeff=arb_mat(len(weights),3,[arb(v)/(1<<32) for a,b in probe for v in (a,b,-a-b)])
        rhs=np.array([[float(coeff[i,j].mid()) for j in range(3)]
                      for i in range(len(weights))])
        proposed=np.linalg.solve(midpoint,rhs)
        trial=arb_mat(len(weights),3,[arb(round(v*(1<<40)))/(1<<40) for v in proposed.flat])
        applied=shifted*trial
        residual=coeff-applied
        tested=coeff.transpose()*trial+trial.transpose()*coeff-trial.transpose()*applied
        residual_squared=sum(signed.square_enclosure(abs(a).upper()) for a in residual.entries())
        norm_cap=(sum(tested[i,i] for i in range(3))+residual_squared/gap).upper()
        vector_norm=sum(signed.square_enclosure(a) for a in coeff.entries())
        probe_constant=(((tau-ex(DELTA))*norm_cap-vector_norm)/gamma).upper()

        probe_mean=list((coeff.transpose()*center).entries())
        roots=[w.sqrt() for w in weights]
        probe_poly=[[2*roots[k]*coeff[k,i]/gamma for k in range(len(weights))]
                    for i in range(3)]
        if not (probe_constant.is_finite() and all(v.is_finite() for v in probe_mean)):
            raise ValueError("Nonfinite residual probe")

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
        field=([],arb(0),[[-2*delta/gamma*coord*c+p for c,p in zip(pg,row,strict=True)]
                         for coord,row in zip(az,probe_poly,strict=True)])
        complete_balance=[p+2*delta/gamma*cg*z for p,z in zip(balance,az)]
        prices=[dual_res+delta/gamma,*complete_balance,*mode,*mean,arb(1),raw,*sine]
        oracle=signed.SignedFieldOracle(stage,rate,panels,grid,field)
        scale=derivative*lam*(1-theta)/gamma
        bound=shape_integral(oracle,u,prices,qeff,scale,local_mean)
        bound+=e+h*s2+sum(p*a for p,a in zip(eta,az))
        bound+=raw*raw_cap+probe_constant+2/gamma*sum(a*b for a,b in zip(probe_mean,az,strict=True))
        bound+=sum(max((s*l).upper(),(s*h).upper()) for s,l,h in zip(sine,lo,hi))
        caps.append((bound-arb(9)/4).upper())
    return max(caps)

def signed_chunk(job):
    stage, rows, raw_metric=job
    ctx.prec=128
    modulus=proof.a_row(raw_metric).upper()
    maximum=arb(-100)
    with patch.object(signed,"RESERVE",RESERVE):
        common=prerequisites(stage)
        for tag,box,dyadic,blend,floor,coeff,amplitude_cut in rows:
            if len(dyadic)!=11 or any(type(m) is not int for m in dyadic):
                raise ValueError(f"Invalid dyadic price in box {tag}")
            if coeff is None or not FLOOR<=Q(floor)<=2 or type(amplitude_cut) is not bool:
                raise ValueError("Invalid negative angular floor, correction or directional probe")
            for panels,grid in ((380,54),(760,95),(1500,190)):
                cap=blend_bound(stage,box,dyadic,panels,grid,common,Q(blend),Q(floor),
                                coeff,modulus,amplitude_cut)
                if cap<0:
                    maximum=max(maximum,cap.upper())
                    break
            else:
                raise ValueError(f"Unverified modal residual probe in box {tag}: {box}")
    return proof.endpoints(maximum)


def priced_chunk(job):
    with patch.multiple(stage47, GAIN=GAIN, CUT=CUT):
        return stage47.priced_chunk(job)


def proof_pins():
    path=Path(__file__)
    return stage80.proof_pins() | {path.name:sha256(path.read_bytes()).hexdigest()}


def replay(tape,pool,workers):
    scope=(tape["rho"],tape["reserve"],tape["stage_index"],tape["gain"],tape["low_a"])
    if scope!=("393/500","1/4000",88,"169/50","19/250"):
        raise ValueError("Changed exact stage-88 scope")
    if tape["full_metric_low"]!={"price":"3","reserve":"1/4000","panels":1400,"bins":128}:
        raise ValueError("Changed low branch")
    state=tape["stage"]
    priced,analytic,blended=tape["cover"]["passed"],tape["cover"]["rejected"],tape["blend_cover"]
    if (len(priced),len(analytic),len(blended),sum(row[-1] for row in blended))!=(94,0,149,1):
        raise ValueError("Changed stage-88 cover counts")
    proof.check_cover_partition([[row[0], row[1]] for row in priced]+
                                [[row[1], row[2]] for row in blended],analytic)
    g=full_resolvent(ex(RATE),state,arb(3),reserve=ex(RESERVE),panels=1400)
    raw=verify_low_amplitude(state,ex(CUT),GAIN,*g[:3],bins=128)
    if not raw<ex(Q(9943,1000000)):
        raise ValueError("Changed low raw moment bound")
    pjobs=[(state,tape["witness"],part) for part in stage47.later.partition(priced,workers)]
    bjobs=[(state,part,proof.endpoints(g[0])) for part in stage47.later.partition(blended,workers)]
    upper=max(map(proof.a_row,pool.map(priced_chunk,pjobs)))
    negative=max(map(proof.a_row,pool.map(signed_chunk,bjobs)))
    if not (upper<arb(9)/4 and negative<0):
        raise ValueError("Incomplete directed high-amplitude support")
    print("Fixed .786 stage 88 gain 169/50, low raw",raw.upper(),"inherited",upper.upper(),
          "blended",negative.upper(),"94 priced, 149 residual directions, one conditioned amplitude",
          flush=True)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--receipt",type=Path,default=RECEIPT)
    parser.add_argument("--workers",type=int,default=3)
    args=parser.parse_args()
    if args.workers<1:
        parser.error("Choose at least one support worker")
    tape=json.loads(lzma.decompress(args.receipt.read_bytes()))
    if tape["source_sha256"]!=proof_pins():
        raise ValueError("Changed stage-88 proof sources")
    ctx.prec=128
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        replay(tape["record"],pool,args.workers)


if __name__=="__main__":
    main()
