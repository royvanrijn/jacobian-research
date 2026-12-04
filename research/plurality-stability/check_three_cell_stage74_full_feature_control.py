"""Verify signed-feature Stage 74 control on two exact high-amplitude rectangles."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from unittest.mock import patch

from flint import arb, ctx
import numpy as np

import check_three_cell_stage74_wide_angular as stage74

RECEIPT = Path(__file__).with_name("three_cell_stage74_full_feature_control.json")
EXPECTED = (
    (("197/250", "74", "6/25", "1/4", "11/36", "1/3", "0", "71/40"),
     "-2137/1000000"),
    (("197/250", "74", "1/4", "2552619/10000000", "7/45", "8/45", "0", "71/40"),
     "-2506/1000000"),
)
GRID_ORDER = 52
PANELS = 10000
CUTOFF = 6
SCALE = 2**23


def a(value):
    fraction = Fraction(str(value))
    return arb(fraction.numerator) / fraction.denominator


def verify(spec, scope, target):
    if (tuple(spec["scope"]) != scope
            or spec["state_sha256"] != sha256(stage74.RECEIPT.read_bytes()).hexdigest()):
        raise ValueError("Unexpected Stage 74 scope or state")
    if (len(spec["supports"]) != 12 or any(len(pair) != 2 for pair in spec["supports"])
            or any(len(row) != 7 for pair in spec["supports"] for row in pair)
            or len(spec["terminal"]) != 7 or len(spec["negative"]) != 6):
        raise ValueError("Incomplete signed-feature support receipt")
    stage, _ = stage74.read_receipt()
    with patch.object(stage74.prior.c, "F1", stage74.FIRST):
        _,_,r,delta,raw_cost,pg,cg,pf,cf,U,_,_,_,_,_,row,_ = stage74.prepare(stage)
    with patch.object(stage74.prior.c.mode.signed,"RESERVE",Fraction(0)):
        _,_,_,G2 = stage74.prior.c.mode.metric(stage)
    d = 1-r*r
    alpha = r/(2*arb.pi())
    pR = raw_cost
    theta = stage74.prior.c.previous.theta
    xi = stage74.prior.c.previous.xi
    pM = a(stage74.FIRST)+5*theta/4+2*(1-theta)-27*xi/16
    c = ((1+theta)/2,(1-theta)/2,xi/8,-xi/8)
    s = (arb(3).sqrt()/2,a("1/2"),arb(3).sqrt()/2,a("-1/2"))
    dj = (arb.pi()/2,-arb.pi()*arb(3).sqrt()/2,-arb.pi(),-arb.pi()*arb(3).sqrt())
    cd = [cj*d for cj,d in zip(c,dj)]
    D = pM-sum(cj*d*d for cj,d in zip(c,dj))
    if not (D > 0 and c[-1] < 0 and all(weight > 0 for weight in c[:-1])):
        raise ValueError("Unexpected signed completion signs")
    sqrtD = D.sqrt()
    N = 1+a(stage["squared_ratio_upper"])
    A0,A1=map(a,scope[2:4])
    a0,a1=map(lambda x:a(x)*arb.pi(),scope[4:6])
    amid=(a0+a1)/2
    center_vec=tuple((A0+A1)/2*b for b in (amid.cos(),amid.sin()))
    vertices=[(Aedge*theta.cos(),Aedge*theta.sin()) for Aedge in (A0,A1) for theta in (a0,a1)]
    vertices.append(tuple(A1*b/((a1-a0)/2).cos() for b in (amid.cos(),amid.sin())))
    rlo,rhi = map(a,scope[-2:])
    L = CUTOFF

    def tail_features(poly, cent):
        return sum(abs(z)*arb(L*L).gamma_upper(arb(i)/2+1)
                   for i,z in enumerate(poly.coeffs()))+abs(cent)*tail_dn

    tail_dn = (-d*(L*L)).exp()/d
    tail_tilt = 2*arb(L*L).gamma_upper(a("3/2"))/arb.pi().sqrt()
    tail_F = tail_features(pf,cf)
    tail_G = tail_features(pg,cg)

    m = GRID_ORDER
    panels = PANELS
    dt = a(L)/panels
    gpoints = [(i,j,m-i-j) for i in range(m+1) for j in range(m-i+1)]

    def dyadic(aa):
        low = int((aa.lower()*SCALE).floor().unique_fmpz())
        high = int((aa.upper()*SCALE).ceil().unique_fmpz())
        if not -(2**62) < low <= high < 2**62:
            raise ValueError("Excessive fixed-point coefficient")
        return low, high

    grid0=[]
    zs=[]
    bs=[]
    for i in range(m+1):
        p=a(i)/m
        z=p-a("1/3")
        gp = ((arb.pi()*p).sin(),(arb.pi()*p).cos(),
              (2*arb.pi()*p).sin(),(2*arb.pi()*p).cos())
        zs.append(z)
        bs.append([x-x0-d*z for x,x0,d in zip(gp,s,dj)])
    for i,j,k in gpoints:
        zz=[zs[i],zs[j],zs[k]]
        grid0.append([sum(x*x for x in zz), (2*zz[0]-zz[1]-zz[2])/arb(6).sqrt(), (zz[1]-zz[2])/arb(2).sqrt()])
    basegrid = np.asarray([[dyadic(x) for x in row] for row in grid0],dtype=np.int64)

    rad=[]
    for j in range(panels):
        y=(j*dt).union((j+1)*dt).nonnegative_part()
        y2=y*y
        dn=2*y*(-d*y2).exp()
        tilt=4*y2*(-y2).exp()/arb.pi().sqrt()
        exp=(-r*r*y2).exp()
        wd=y*row(y)*exp*dn/4
        ff=(pf(y)*exp-cf)*dn
        gg=(pg(y)*exp-cg)*dn
        rad.append((dn,tilt,wd,ff,gg))

    def score_coeffs(pp,nn=None):
        # The 12 positive coordinates are 9 label-wise remainders plus three
        # centered h coordinates. The negative coordinates add 3 linear means.
        bb=[[arb(0) for _ in range(4)] for _ in range(3)]
        zz=[arb(0) for _ in range(3)]
        v=pp[9:]
        v0=sum(v)/3
        for i in range(3):
            for j in range(4):
                bb[i][j]=(v[i]-v0)*cd[j]/sqrtD
                if j<3:
                    bb[i][j]+=c[j].sqrt()*pp[3*i+j]
        if nn is not None:
            w=nn[3:]
            w0=sum(w)/3
            for i in range(3):
                zz[i]=-2*sqrtD*w[i]
                for j in range(4):
                    bb[i][j]+=2*c[j]*s[j]+2*(w[i]-w0)*cd[j]/sqrtD
                bb[i][3]-=2*(-c[3]).sqrt()*nn[i]
        return bb,zz

    def grids(bb,zz):
        dd=[[sum(bb[i][j]*bs[k][j] for j in range(4))+zz[i]*zs[k]
             for k in range(m+1)] for i in range(3)]
        feature_bounds=[dyadic(sum(dd[i][k] for i,k in enumerate(t))) for t in gpoints]
        result=np.concatenate((basegrid,np.asarray(feature_bounds,np.int64)[:,None,:]),axis=1)
        hj=(arb.pi()**2,arb.pi()**2,4*arb.pi()**2,4*arb.pi()**2)
        curv=max(sum(abs(zz)*k for zz,k in zip(b,hj)).upper() for b in bb)
        score_abs=sum((a("2/3")*abs(z)+sum(abs(x)*k for x,k in zip(b,hj))*a("2/9"))
                      for z,b in zip(zz,bb))
        return result,curv,score_abs

    def sum_grid_max(coef, grid):
        maxc=int(np.max(np.abs(coef)))
        maxg=int(np.max(np.abs(grid)))
        if 4*maxc*maxg >= 2**62:
            raise ValueError(f"Fixed-point product overflow {maxc=} {maxg=}")
        total=0
        for l in range(0,len(coef),48):
            rows=coef[l:l+48]
            up=np.zeros((len(rows),len(grid)),dtype=np.int64)
            for k in range(4):
                c0=rows[:,k,0,None]
                c1=rows[:,k,1,None]
                g0=grid[None,:,k,0]
                g1=grid[None,:,k,1]
                up += np.maximum(np.maximum(c0*g0,c0*g1),np.maximum(c1*g0,c1*g1))
            total += sum(map(int,up.max(axis=1)))
        return a(total)*dt/(SCALE*SCALE)

    def upper(prices, pp,nn=None,vertex=None):
        eta,plo,phi,*vec = list(map(a,prices))
        if not (eta>=0 and plo>=0 and phi>=0):
            raise ValueError("Uncertified shape prices")
        lam,bet=vec[:2],vec[2:]
        term=(nn is not None)
        if term and vertex is None:
            return max(upper(prices, pp, nn, vertex) for vertex in vertices)
        if term:
            kc=((U-delta*G2)+(eta*N-plo*rlo+phi*rhi)).upper()
            wm=alpha
            kt=(plo-phi+alpha*pR)
            kw=-(eta+delta)
        else:
            kc=(eta*N-plo*rlo+phi*rhi).upper()
            wm=arb(1)
            kt=(plo-phi)
            kw=-eta
        def constant(vec):
            if kc>=0:
                piece=sum(x*x for x in vec)
            else:
                piece=sum(c*(2*x-c) for x,c in zip(vec,center_vec))
            return (kc*piece-2*sum(v*w for v,w in zip(lam,vec))).upper()
        if vertex is not None:
            const=constant(vertex)
        else:
            const=max(map(constant,vertices))
        bb,zz=score_coeffs(pp,nn)
        grid,curv,score_abs=grids(bb,zz)
        def vector(f,g,n,li,bi,ai):
            field=li*f+bi*n
            if term:
                field+=delta*ai*g
            return 2*field
        coeff_rad=[]
        hcorr=arb(0)
        for dn,tilt,wd,ff,gg in rad:
            c2=kw*wd+kt*tilt
            c1=[vector(ff,gg,dn,l,b,u) for l,b,u in zip(lam,bet,vertex or (arb(0),arb(0)))]
            cscore=wm*tilt
            coeff_rad.append([dyadic(x) for x in (c2,*c1,cscore)])
            hcorr+=2*max(arb(0),-c2.lower())+curv*cscore.upper()
        core=sum_grid_max(np.asarray(coeff_rad,np.int64),grid)+hcorr*dt/(3*m*m)
        tail=tail_tilt*(a("2/3")*max(arb(0),kt.upper())+wm*score_abs)
        tail+=2*a("2/3").sqrt()*(sum(abs(v) for v in lam)*tail_F
                               +sum(abs(v) for v in bet)*tail_dn)
        if term:
            tail+=2*delta*a("2/3").sqrt()*sum(abs(v) for v in vertex)*tail_G
        return (const+core+tail).upper()

    LB,UB=[],[]
    for i,pair in enumerate(spec["supports"]):
        pts=[arb(0)]*12
        pts[i]=arb(1)
        lo=-upper(pair[0],[-x for x in pts])
        hi=upper(pair[1],pts)
        if not hi >= lo:
            raise ValueError("Empty feature enclosure")
        LB.append(lo); UB.append(hi)
        print("feature",i,lo,hi,flush=True)
    qbar=list(map(a,spec["negative"]))
    terminal=upper(spec["terminal"],[l+u for l,u in zip(LB,UB)],qbar)
    terminal+=alpha*(sum(x*x for x in qbar)-sum(l*u for l,u in zip(LB,UB)))
    print("bound",terminal,"normalized while negative (worst uses A_max)",terminal/(a(scope[3])**2),flush=True)
    if not terminal < a(target):
        raise ValueError("No directed high rectangle exclusion")


def main():
    ctx.prec = 128
    receipts = json.loads(RECEIPT.read_text())
    for spec, (scope, target) in zip(receipts, EXPECTED, strict=True):
        print("Stage 74 feature control", *scope[2:], flush=True)
        verify(spec, scope, target)


if __name__ == "__main__":
    main()
