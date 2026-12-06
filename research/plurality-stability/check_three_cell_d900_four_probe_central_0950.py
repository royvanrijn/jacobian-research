"""Directed four-probe central-region comparison throughout [.892,.950]."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
import lzma
from math import factorial
from pathlib import Path
from types import FunctionType

from flint import arb,arb_mat,arb_poly,ctx
import check_three_cell_d900_joint_moment_0920 as joint
import check_three_cell_radial_angular_price_secants as secants
from check_three_cell_d900_retained_radial_heads_0950 import DEGREE,LEFT,RIGHT,PACKET,TAIL_CAP
from check_three_cell_moderate_radial_moment_tube import integrate_poly
from check_three_cell_radial_angular_price_band import END,SCALE
from check_three_cell_radial_angular_prices import enclose,positive_pivots
from check_three_cell_radial_minimum_pressure import phase_probe
from check_three_cell_scaled_hermite_chord import verify_piecewise_scaled_chord,verify_quadratic_cap
from check_three_cell_sharp_angular_diagonal import sharp_rows

INPUT=Path(__file__).with_name("three_cell_d900_four_probe_central_0950.json.xz")
C=Q(".768")
SCHED=((Q(0),C),)
RATES=tuple(map(Q,(".892",".935",".9425",".950")))
BOX=tuple(map(Q,(".172",".201",".166",".196",".105",".280",".080",".230")))
RADIUS=tuple(map(Q,(".043",".040")))
SLOPE=Q(".1078")
RESERVES=(
    tuple(map(Q,(".00515",".00168",".000878",".000058"))),
    tuple(map(Q,(".0054",".00193",".00112",".000308"))),
)
CURVATURE=tuple(map(Q,("2.43","2.95","3.60")))


def with_globals(fn,**updates):
    return FunctionType(fn.__code__,dict(fn.__globals__,**updates),fn.__name__,fn.__defaults__)


def fast_range(coef,a,b):
    half=(b-a)/2
    translate=(arb_poly(coef)(arb_poly([(a+b)/2,1]))).coeffs()
    if not translate:
        return arb(0)
    err=arb(0)
    for x in reversed(translate[1:]):
        err=(err+abs(x))*half
    return (translate[0]-err).union(translate[0]+err)


def source():
    data=json.loads(PACKET.read_text())[-1]
    assert (Q(data["left"]),Q(data["right"]),Q(data["c"]),data["degree"])==(LEFT,RIGHT,C,DEGREE)
    orig=joint.directions()
    coeff=tuple(row+(Q(0),)*(DEGREE-len(row))for row in orig)
    coeff+=tuple(tuple(Q(v,2**24)*RIGHT**n for n,v in enumerate(row,1))for row in data["extras"])
    theta=tuple(tuple(Q(x,2**36)for x in row)for row in data["penalty"])
    return coeff,theta


def outside(price,theta,h0,radius,lm,A,b):
    Qmat=arb_mat([[enclose(theta[i//2][j//2]*(2 if i%2==j%2 else -1))
                   for j in range(8)]for i in range(8)])
    positive_pivots(Qmat)
    h0=arb_mat([[enclose(x)]for x in h0])
    e=tuple(Q(a-b,SCALE)for row in price["eta"]for a,b in zip(row[:-1],row[1:]))
    d=arb_mat([[enclose(a-sum(v*row[j]for v,row in zip(lm,A,strict=True)))]
               for j,a in enumerate(e)])
    v=2*Qmat*h0+d
    base=(h0.transpose()*(Qmat*h0+d))[0,0]
    dual2=(v.transpose()*Qmat.inv()*v)[0,0]
    dual=dual2.nonnegative_part().sqrt()
    return base+enclose(radius**2)+enclose(radius)*dual+sum(enclose(v*u)for v,u in zip(lm,b,strict=True)),dual


def verify_attainment(coeff,theta,center,geo,caps,edges,p,*,wider=False):
    t=tuple(-enclose(a).log()for a in edges[:-1])
    lag=tuple(joint.laguerre_values(a,DEGREE)for a in t)
    e=tuple(tuple(enclose(a)*(L[n-1]-L[n])for n in range(1,DEGREE+1))
              for a,L in zip(edges[:-1],lag,strict=True))+((arb(0),)*DEGREE,)
    M=tuple(tuple(sum(enclose(q)*(v[n]-u[n])for q,u,v in zip(col,e,e[1:]))
                  for n in range(DEGREE))for col in zip(*p,strict=True))
    beta=tuple(tuple(sum(enclose(c)*u for c,u in zip(probe,col,strict=True))for col in M)for probe in coeff)
    h=tuple(x for a,b,c in beta for x in (a,-c))
    assert all(sum(enclose(u)*v for u,v in zip(row,h,strict=True))<enclose(b)for row,b in zip(geo,caps,strict=True))
    d=tuple(tuple(a-b for a,b in zip((u,v-u,-v),(enclose(x),enclose(y-x),enclose(-y)),strict=True))
                  for (u,v),(x,y) in zip(zip(h[::2],h[1::2],strict=True),zip(center[::2],center[1::2],strict=True),strict=True))
    quad=sum(enclose(theta[i][j])*sum(a*b for a,b in zip(d[i],d[j],strict=True))
              for i in range(4)for j in range(4))
    if wider:
        assert enclose(Q(".18902"))<h[1]<enclose(Q(".18903"))
        assert enclose(Q(".00428"))<quad<enclose(Q(".00429"))
        assert enclose(RADIUS[0]**2)<quad<enclose(RADIUS[0]**2)+enclose(SLOPE)*(h[1]-enclose(BOX[2]))
        print("verified slanted-region law",tuple(float(v.mid())for v in h),
              "distance squared",float(quad.upper()),flush=True)
        return
    assert quad < enclose(Q("7e-10"))
    print("verified exact attained law",tuple(float(v.mid())for v in h),
          "distance squared",float(quad.upper()),flush=True)
    phi,_=phase_probe()
    cuts=tuple(u.nonnegative_part().sqrt() for u in t)+(None,)
    probes=tuple(integrate_poly(phi,a,b,arb(1)) for a,b in zip(cuts[:-1],cuts[1:],strict=True))
    ap7=tuple(sum(enclose(q-Q(1,3))*v for q,v in zip(row,probes,strict=True))
              for row in zip(*p,strict=True))
    assert all(-enclose(Q(".107"))<q<enclose(Q(".120"))for q in ap7)
    assert h[1]<enclose(Q(".167"))
    print("AP7 width-law example",tuple(float(u.mid())for u in ap7),flush=True)
    r=enclose(Q(".920"))
    d=1-r*r
    masses=[arb(0)]*len(p)
    for n in range(1,187,2):
        alpha=1+arb(n)/2
        w=d*(2*r)**n*alpha.gamma()**2*secants.q(n,1)/factorial(n)
        for j,(a,b) in enumerate(zip(t,t[1:]+(None,),strict=True)):
            masses[j]+=w*secants.gamma_strip(alpha,a,b,d,d)
    sine=tuple(sum(w*enclose(v).sin_pi() for w,v in zip(masses,col,strict=True))/sum(masses)
               for col in zip(*p,strict=True))
    assert all(a>enclose(Q(".60")) for a in sine)
    print("first angular sine means",tuple(float(a.mid())for a in sine),flush=True)



def replay_endpoint(edges,center,box,caps,entry):
    rate=Q(entry["rate"])
    ctx.prec=1200
    coeff,theta=source()
    width,radial,polar,diag,angle=params=tuple(entry["resolution"])
    assert width>0 and radial>0 and 0<angle<=diag==polar
    g=tuple(tuple(map(Q,row)) for row in entry["template"])
    assert g[-1]==(Q(0),)*3 and len(g)+1==len(edges)
    assert all(len(row)==3 and sum(row)==0 for row in g)
    weights=tuple(a-b for a,b in zip(edges,edges[1:]))
    assert all(sum(a*b for a,b in zip(weights,row,strict=True))==0
               for row in zip(*g,strict=True))
    price=entry["price"]
    assert len(price["eta"])==len(coeff)
    assert all(sum(row)==0 and len(row)==3 for row in price["eta"])
    assert all(type(v) is int for row in price["eta"] for v in row)
    assert all(type(v) is int for v in price["balance"])
    assert all(type(v) is int for table in price["probes"]for row in table for v in row)
    lm=tuple(map(Q,entry["multipliers"]))
    assert len(lm)==len(caps) and lm[3]>0 and all(a==0 for j,a in enumerate(lm) if j!=3)

    # Reuse the pointwise radial/angle algorithm without changing the existing
    # checkers. This proof freezes only the radial diagonal row at LEFT.
    # A full width triangle bypasses any assumption needed for width clipping.
    prepare=with_globals(secants.prepare.__wrapped__,
                         sharp_rows=lambda rate,fine:sharp_rows(LEFT,fine),poly_at_range=fast_range)
    certify=with_globals(secants.certify_price,prepare=prepare,width_radius=lambda *args:None)
    complete=with_globals(joint.complete,N=DEGREE)
    completion=complete(rate,coeff,sharp_rows(LEFT,True),price,theta,SCHED,edges,g,TAIL_CAP)
    _,bound=certify((rate,rate,edges,0,price,SCHED,Q(1),True,True,(Q(1),coeff),params),
                    radial_residual=completion)
    tail=(1+rate)*rate**(polar+1)
    result=[]
    for radius in RADIUS:
        out,dual=outside(price,theta,center,radius,lm,box,caps)
        assert enclose(SLOPE)*(1+dual/enclose(2*radius))<enclose(lm[3])
        mantissa,exponent=(out+enclose(bound+tail)).upper().man_exp()
        result.append(Q(int(mantissa))*Q(2)**int(exponent))
    print(rate,"intercept",float(bound),"polar tail",float(tail),
          "gain uppers",tuple(float(x)for x in result),flush=True)
    return rate,tuple(result)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    with lzma.open(INPUT,"rt") as file:
        data=json.load(file)
    edges=tuple(map(Q,data["edges"]))
    assert edges[0]==1 and edges[-1]==0 and all(a>b for a,b in zip(edges,edges[1:]))
    center=tuple(map(Q,data["center"]))
    assert len(center)==8
    box=tuple(tuple((1 if j%2==0 else -1)if i==j//2 else 0 for i in range(8))for j in range(8))
    caps=tuple((-1 if j%2 else 1)*BOX[j^1]for j in range(8))
    assert box==tuple(tuple(map(Q,row))for row in data["box"]) and caps==tuple(map(Q,data["caps"]))

    ctx.prec=500
    coeff,theta=source()
    xy=tuple(map(Q,data["witness_edges"]))
    assert xy[0]==1 and xy[-1]==0 and all(a>b for a,b in zip(xy,xy[1:]))
    weights=tuple(a-b for a,b in zip(xy,xy[1:]))
    for key in ("witness","wider_witness"):
        p=tuple(tuple(map(Q,row))for row in data[key])
        assert len(p)+1==len(xy)
        assert all(len(row)==3 and sum(row)==1 and min(row)>=0 for row in p)
        assert all(sum(a*b for a,b in zip(weights,row,strict=True))==Q(1,3)
                   for row in zip(*p,strict=True))
        verify_attainment(coeff,theta,center,box,caps,xy,p,wider=key=="wider_witness")

    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs=[pool.submit(replay_endpoint,edges,center,box,caps,row)for row in data["rates"]]
        endpoints=[job.result()for job in jobs]
    assert tuple(rate for rate,_ in endpoints)==RATES
    ctx.prec=120
    verify_quadratic_cap()
    for j,(radius,reserves) in enumerate(zip(RADIUS,RESERVES,strict=True)):
        assert all(gains[j] < -u for (_,gains),u in zip(endpoints,reserves,strict=True))
        bounds=tuple(left*verify_piecewise_scaled_chord((left,right),(cap,),L,U)
                     for left,right,cap,L,U in zip(RATES,RATES[1:],CURVATURE,reserves,reserves[1:]))
        margin=min(bounds)
        assert margin>(Q(".0000575") if j==0 else Q(".0003055"))
        print("radius",radius,"uniform deficit lower bound",float(margin),flush=True)


if __name__=="__main__":
    main()
