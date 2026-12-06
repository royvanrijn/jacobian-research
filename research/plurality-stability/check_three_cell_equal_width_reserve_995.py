"""Directed signed same-width reservoir rows for the .995 fixture."""
from dataclasses import dataclass
from fractions import Fraction as Q
import argparse
import json
from functools import cache
from multiprocessing import Pool
from pathlib import Path

from flint import arb, ctx

ctx.prec = 120

from check_three_cell_box_shape_two_mode_995 import cosine, ratio
import three_cell_equal_width_reserve_primitives as angular
norm=angular.norm
PI=angular.PI
PI2=angular.PI2
rho=norm(Q(199,200))
d=1-rho*rho
kernel_factor=2*rho/d**2
scale_a=2*rho/d
SOURCE=Path(__file__).with_name("three_cell_signed_two_mode_no_go_995.json")
PROPOSAL=Path(__file__).with_name("three_cell_equal_width_reserve_995.json")
EB=Q(3,125)


@dataclass
class Panel:
    width: Q
    lo: arb
    hi: arb
    measure: arb
    mean: arb
    variance: arb


def half_tail(q):
    return q.sqrt().erfc()+2*q.sqrt()*(-q).exp()/PI.sqrt()


def moments(s,t):
    # ∫_{s,t}sqrt(u) exp(-u/d) du and first two moments of sqrt(u).
    fac=d*d.sqrt()*PI.sqrt()/2
    m0=fac*(half_tail(s/d)-half_tail(t/d))
    m1=d*((s+d)*(-s/d).exp()-(t+d)*(-t/d).exp())
    m2=3*d*m0/2+d*(s*s.sqrt()*(-s/d).exp()-t*t.sqrt()*(-t/d).exp())
    mean=m1/m0
    variance=m2/m0-mean**2
    assert m0>0 and variance>0
    return m0,mean,variance


def panels(split):
    data=json.loads(SOURCE.read_text())
    e=tuple(map(Q,data["survival"]))
    px=tuple(map(Q,data["single_label_mass"]))
    assert data["rate"]=="199/200"
    assert all(0<=w<Q(1,2) for w in px)
    assert len(px)==158 and len(e)==159 and e[0]==1 and e[-1]==0
    assert all(l>u for l,u in zip(e[:-1],e[1:],strict=True))
    assert sum((l-u)*w for l,u,w in zip(e[:-1],e[1:],px,strict=True))==Q(1,3)
    result=[]
    for a,b,w in zip(e[:-1],e[1:],px,strict=True):
        if b<Q(17,125):
            break
        for j in range(split):
            u,v=a+(b-a)*Q(j,split),a+(b-a)*Q(j+1,split)
            s,t=-norm(u).log(),-norm(v).log()
            result.append(Panel(w,s.sqrt(),t.sqrt(),*moments(s,t)))
    return result


def self_prefix(a, widths, grid):
    """Prefix of b(s)^2 w1(s) exp(a cos) and its a derivative."""
    prevs=[Q(0) for _ in widths]
    accum=[[arb(0),arb(0)] for _ in widths]
    for q in grid:
        s=norm(q)
        c=(PI2*s).cos()
        e=(a*c).exp()
        entries=[]
        for i,width in enumerate(widths):
            m=min(width,q)
            w=norm(m)
            if m > prevs[i]:
                _,j1,_,j3=angular.gauss_primitives(a,norm(prevs[i]),w,1,derivative=True)
                accum[i][0]+=j1
                accum[i][1]+=j3
                prevs[i]=m
            else:
                assert m==prevs[i]
            val=(2*accum[i][0]-w*w*e)/a
            derivative=(2*accum[i][1]-w*w*c*e-val)/a
            entries.append((val,derivative))
        yield entries


def H(z,w):
    s,h=norm(z),norm(min(z,w))
    c,u=(PI2*h).cos(),(PI2*h).sin()
    p=-h*h*c+2*h*u/PI2+2*(c-1)/PI2**2
    return p+h*h*(c-(PI2*s).cos())


def positive_upper(a):
    return max(arb(0),a.upper())


def positive_lower(a):
    return max(arb(0),a.lower())


def replay_row(i,regions,grid,lookup,heads=None):
    source=regions[i]
    p=source.width
    b=(1-p)/2
    n=len(grid)-1
    # shape cost guard holds on [grid[j], grid[j+1]].
    demand=[[[arb(0) for _ in range(n)] for _ in range(2)] for _ in range(2)]
    curv=[[arb(0) for _ in range(n)] for _ in range(2)]
    reserve=[[[arb(0) for _ in range(n)] for _ in range(2)] for _ in range(2)]
    shape_count=0
    reservoir_count=0
    ideal=arb(0)
    tangent=arb(0)
    ns=[arb(0),arb(0)]; vs=[arb(0),arb(0)]; curvature_u=arb(0); curvature_v=arb(0)
    for jtarget,target in enumerate(regions):
        q=target.width
        a0=scale_a*source.mean*target.mean
        a_hi=scale_a*source.hi*target.hi
        a_lo=scale_a*source.lo*target.lo
        mass=kernel_factor*source.measure*target.measure
        mix=lookup(i,jtarget)
        ell=abs(p-q)/4
        h=(2-p-q)/4
        states=[]
        avals=[a0,scale_a*source.lo*target.mean,scale_a*source.hi*target.mean]
        if mix>0:
            states=[angular.DirectedShape(a,ell,h,EB) for a in avals]
        if heads is not None and p!=q:
            ju,jv=heads[jtarget]
            iu,iv=heads[i]
            su=ju/iu if p!=0 else arb(0)
            tv=jv/iv
            tu=iu/ju if q!=0 else arb(0)
            tw=iv/jv
            Bp,Bq=beta(p),beta(q)
            support=2*Bp*Bq
            cp,cq=cap(p),cap(q)
            dp,dq=1-cp,1-cq
            errU=positive_upper((cp*su+cq*tu)/2-(cp*cq).sqrt())
            errV=positive_upper((dp*tv+dq*tw)/2-(dp*dq).sqrt())
            pls=2*support*su
            qls=support*(su-tv)
            qvs=support*tv
            P=[cheap_coeff(p,q,a) for a in avals]
            QP=[cheap_coeff((1-p)/2,(1-q)/2,a) for a in avals]
            if states:
                QP=[(1-norm(mix))*o+norm(mix)*l.normalized_first for o,l in zip(QP,states)]
            e0=max((a_hi-a0).upper(),(a0-a_lo).upper())
            scale_mu=(scale_a*target.hi)**2*e0.exp()
            curvature_u+=mass*scale_mu*(pls*P[0]+positive_upper(qls)*QP[0])
            curvature_v+=mass*scale_mu*qvs*QP[0]
            for k0,rv in enumerate((source.lo,source.hi)):
                aa=avals[k0+1]
                hi0=scale_a*rv*target.hi
                lo0=scale_a*rv*target.lo
                dr=max((hi0-aa).upper(),(aa-lo0).upper())
                err=arb(1)/2*(scale_a*rv)**2*target.variance*dr.exp()
                ns[k0]+=mass*(pls*P[k0+1]+qls*QP[k0+1].union(QP[k0+1]*(1+err)))
                vs[k0]+=mass*qvs*QP[k0+1]
            sqA=scale_a**2*((source.mean**2+source.variance)*(target.mean**2+target.variance)
                            -(source.mean*target.mean)**2)
            eps=arb(1)/2*sqA*e0.exp()
            gamma=4*Bp*Bq*(PI*norm((p-q)/4)).sin()**2
            ideal+=mass*QP[0]*gamma
            tangent+=mass*(1+eps)*support*(2*P[0]*errU+QP[0]*(errU+errV))
            if states and p>q:
                C0=states[0].normalized_anchor*norm(ell)**2
                reserve_head=positive_lower(1-eps*(2+a_hi)/a0)
                ideal+=2*mass*norm(mix)*positive_lower(C0)*reserve_head
        if p==q:
            reservoir_count+=1
            for j,parts in enumerate(self_prefix(a0,(p,b),grid[:-1])):
                for label,(v,dv) in enumerate(parts):
                    dv *= scale_a*target.mean
                    # Jensen in target, then tangent lower in source.
                    for k,u in enumerate((source.lo,source.hi)):
                        reserve[k][label][j]+=mass*(v+dv*(u-source.mean))
            continue
        if p<=q or mix==0:
            continue
        assert grid[1]<2*ell and grid[1]<EB*(h-ell)
        mass*=norm(mix)
        shape_count+=1
        e0=max((a_hi-a0).upper(),(a0-a_lo).upper())
        scale_curv=(scale_a*target.hi)**2*(2+a_hi)*e0.exp()/a0
        center=states[0]
        C0=positive_upper(center.normalized_anchor)*norm(ell)**2
        for j,P0 in enumerate(center.normalized_prefix(grid[1:])):
            Cright=C0 if grid[j+1]>=2*ell else arb(0)
            Cleft=C0 if grid[j]>=2*ell else arb(0)
            curv[0][j]+=2*mass*scale_curv*Cright
            curv[1][j]+=2*mass*scale_curv*(positive_upper(P0)+Cleft)
        for k,radius in enumerate((source.lo,source.hi)):
            a=scale_a*radius*target.mean
            edge=states[k+1]
            tmax=scale_a*radius*target.hi
            tmin=scale_a*radius*target.lo
            eps=arb(1)/2*(scale_a*radius)**2*target.variance*(2+tmax)/a
            de=max((tmax-a).upper(),(a-tmin).upper())
            eps*=de.exp()
            C=edge.normalized_anchor*norm(ell)**2
            Cplus=2*mass*positive_upper(C)*(1+eps)
            Cminus=2*mass*positive_lower(C)*positive_lower(1-eps)
            for j,P in enumerate(edge.normalized_prefix(grid[1:])):
                if grid[j+1]>=2*ell:
                    demand[k][0][j]+=Cplus
                demand[k][1][j]+=2*mass*positive_upper(P)*(1+eps)
                if grid[j]>=2*ell:
                    demand[k][1][j]-=Cminus
    U=(source.hi-source.lo)**2/8
    costs=[arb(0),arb(0)]
    where=[-1,-1]
    for label,w in enumerate((p,b)):
        if w==0:
            continue
        # The first angular interval has zero demand.
        for j,z in enumerate(grid[1:-1],1):
            values=tuple((demand[k][label][j]-reserve[k][label][j]).upper()
                         for k in (0,1))
            debit=positive_upper((max(values)+U*curv[label][j])/H(z,w))
            if debit>costs[label]:
                costs[label]=debit
                where[label]=j
    if heads is None:
        return costs,where,shape_count,reservoir_count
    bb=beta(p)
    dd=(min(v.lower() for v in ns)-U*curvature_u-4*bb**2*costs[0]).lower()
    vv=(min(v.lower() for v in vs)-U*curvature_v-2*bb**2*costs[1]).lower()
    cp=cap(p)
    penalty=max(arb(0),positive_upper(-vv*(1-cp)),positive_upper(-dd*cp),
                positive_upper(-vv-dd*cp))
    return ideal.lower(),tangent.upper(),penalty,costs,where,shape_count,reservoir_count


@cache
def beta(p):
    return (PI*norm((1-p)/2)).sin()/PI


@cache
def cap(p):
    return (PI*norm(p/2)).sin()**2


@cache
def cheap_exponents(p,q):
    if p==0 or q==0:
        return None
    z0=-ratio(p,q)/4
    v=cosine(p+q)
    if not v>z0:
        return z0,z0
    left=2*z0-v
    if left.overlaps(arb(-1)):
        return z0,z0
    return (left if left>-1 else arb(-1)),v


def cheap_coeff(p,q,a):
    exponents=cheap_exponents(p,q)
    if exponents is None:
        return arb(0)
    if a.is_zero():
        return arb(1)
    left,right=exponents
    if left.overlaps(right):
        return (a*left).exp()
    return ((a*right).exp()-(a*left).exp())/(a*(right-left))


SETUP={}


def pool_row(i):
    regs,grid,params,proposal=SETUP["evidence"]
    cut,choice,frac=params
    def lookup(j,k):
        p,q=regs[j].width,regs[k].width
        if p==q:
            return Q(0)
        if not scale_a*regs[j].hi*regs[k].hi<32:
            return Q(0)
        m=j if p>q else k
        ell=abs(p-q)/4
        if ell>cut[0]:
            return Q(1)
        return frac[m] if choice[m] and ell>cut[choice[m]] else Q(0)
    z=replay_row(i,regs,grid,lookup,proposal)
    # Transfer the one-sided dyadic endpoints losslessly between workers.
    return i,tuple(tuple(map(int,a.man_exp())) for a in z[:3]),str(z[3:])


def run():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--angles",type=int,default=192)
    cli.add_argument("--annuli",type=int,choices=(105,147),default=147,
                     help="Retain pairs within the first 105 or 147 fixture annuli.")
    cli.add_argument("--rows",nargs="+",type=int,default=(-1,))
    cli.add_argument("--jobs",type=int,default=1)
    cli.add_argument("--outfile",type=Path)
    args=cli.parse_args()
    assert args.angles>0 and args.jobs>0
    ctx.prec=120
    full_regions=panels(6)
    regions=full_regions[:6*args.annuli]
    grid=tuple(Q(j*j,2*args.angles**2) for j in range(args.angles+1))
    inputs=json.loads(PROPOSAL.read_text())
    assert len(inputs["u"])==len(inputs["v"])==len(full_regions)==882
    assert len(regions)==6*args.annuli
    params=tuple(map(Q,inputs["cuts"])),inputs["choice"],tuple(map(Q,inputs["factors"]))
    cuts, choices, factors=params
    assert len(choices)==len(factors)==len(full_regions)
    assert cuts[0]==Q(11,500) and all(0<c<=cuts[0] for c in cuts)
    assert all(isinstance(j,int) and 0<=j<len(cuts) for j in choices)
    assert all(0<=f<=1 for f in factors)
    proposed=[(norm(Q(u)),norm(Q(v))) for u,v in zip(inputs["u"],inputs["v"],strict=True)]
    assert all(v>0 and (u>0 or (u==0 and row.width==0)) for (u,v),row in zip(proposed,full_regions,strict=True))
    SETUP["evidence"]=(regions,grid,params,proposed)
    rows=range(len(regions)) if tuple(args.rows)==(-1,) else args.rows
    def report(results):
        total=[arb(0),arb(0),arb(0)]
        out={}
        for i,z,diagnostic in results:
            for j,val in enumerate(z):
                total[j]+=arb(val)
            out[i]=list(z)
            if len(rows)<20 or len(out)%20==0:
                print(i,len(out),regions[i].width,[str(arb(val)) for val in z],diagnostic, "partial",total[0]-total[1]-total[2],flush=True)
        if args.outfile:
            args.outfile.write_text(json.dumps(out))
        loss=(total[0]-total[1]-total[2]).lower()
        print("final",total,"loss lower",loss,flush=True)
        if tuple(args.rows)==(-1,):
            assert set(out)==set(range(len(regions)))
            assert loss > norm(Q(76523,10**9))
    if args.jobs==1:
        report(map(pool_row,rows))
    else:
        with Pool(args.jobs) as pool:
            report(pool.imap_unordered(pool_row,rows))


if __name__=="__main__":
    run()
