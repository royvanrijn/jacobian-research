"""Directed per-label exact aligned-stability exclusion of a .95 stress tube."""
from fractions import Fraction as Q
import argparse
import json
from pathlib import Path

from flint import arb, arb_mat, ctx
from check_three_cell_aligned_pair_midpoint import cosine_weights
from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_radial_angular_prices import enclose

DATA=Path(__file__).with_name("three_cell_individual_phase_tube.json")
def head(r):
    n=200
    while (1+r)*r**(n+1)>Q(1,100000):
        n+=50
    return n


def fixture():
    widths=tuple(map(Q,json.loads(DATA.read_text())["p"]))
    assert len(widths)==48 and min(widths)>=0 and max(widths)<=1
    assert sum(widths)==16
    return widths


def lower_label_threshold(r):
    # Plackett's formula plus a monotone angular Riemann sum.
    q=enclose(Q(4307,10000))
    assert (1+(q/arb(2).sqrt()).erf())/2 < arb(2)/3
    x=enclose(r)
    pi=arb.pi()
    n=256
    h=x.asin()/n
    H=h*sum((-q*q/(1+(j*h).sin())).exp() for j in range(1,n+1))/(2*pi)
    return 3*((-x).acos()**2-(x/2).acos()**2)/(4*pi*pi)-2*H


def upper_arc(widths,r):
    N=head(r)
    x=enclose(r)
    pi=arb.pi()
    d=1-x*x
    survival=[Q(j,48) for j in range(48,-1,-1)]
    def gamma(p):
        if p==0:
            return [arb(0)]*(N+1)
        a=-enclose(p).log()/d
        return [(-a).exp(),*gamma_survival(a,N)]
    tails=list(map(gamma,survival))
    mass=arb_mat([[a[n]-b[n] for a,b in zip(tails,tails[1:])]
                   for n in range(N+1)])
    responses=arb_mat([[enclose(w),*[arb.sin_pi(m*enclose(w)) for m in range(1,N+1)]]
                        for w in widths])
    table=mass*responses
    weights=[d,d*x*pi/2]
    for n in range(2,N+1):
        weights.append(weights[n-2]*enclose(r*r*Q(n,n-1)))
    energy=arb(0)
    for n in range(N+1):
        k=arb(0)
        for m,a in cosine_weights(n):
            if m:
                k+=enclose(a)*table[n,m]**2/(m*pi)**2
            else:
                k+=enclose(a)*table[n,0]**2
        energy+=weights[n]*k
    # Positive polar expansion and angular Parseval mass ≤1 per tilt.
    return energy+(1+x)*x**(N+1)-arb(1)/9


def label_slope(r):
    x=enclose(r)
    pi=arb.pi()
    y=1-x*x
    v=1-x*x/4
    a=(-x).acos()
    b=(x/2).acos()
    q0=enclose(Q(4307,10000))
    q1=enclose(Q(4308,10000))
    erf=lambda q: (1+(q/arb(2).sqrt()).erf())/2
    assert erf(q0)<arb(2)/3<erf(q1)
    q=q0.union(q1)
    return 3*(a/y.sqrt()+b/(2*v.sqrt()))/(2*pi*pi)-(-q*q/(1+x)).exp()/(pi*y.sqrt())


def slab_test(a,b,S_A,S_B,D_A,D_B,s_A,s_B):
    x0,x1=enclose(a),enclose(b)
    SA,SB=S_A.upper(),S_B.upper()
    DA,DB=D_A.lower(),D_B.lower()
    dA,dB=s_A.lower(),s_B.upper()
    raw_cross=(DB-DA-dB*(x1-x0))/(dA-dB)
    c=max(a,min(b,a+Q(round(float(raw_cross)*2**30),2**30)))
    z=enclose(c)
    linear=SA+(SB-SA)*(z-x0)/(x1-x0)
    gaps=(DA-SA,DB-SB,DA+dA*(z-x0)-linear,DB+dB*(z-x1)-linear)
    # Choose the stronger tangent at the partition point and use its
    # midpoint plus endpoint bounds. At the intersection the two are
    # almost equal; requiring both margins is harmless and simpler.
    return min(g.lower() for g in gaps)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--point",type=Q)
    args=parser.parse_args()
    ctx.prec=300
    p=fixture()
    if args.point is not None:
        r=args.point
        print(r,"prototype arc excess",float(upper_arc(p,r).upper()),flush=True)
        return
    edges=tuple(map(Q,(".88",".92",".95",".97",".98",".985",".99")))
    table=[(upper_arc(p,r),lower_label_threshold(r),label_slope(r)) for r in edges]
    for a,b,(S_A,D_A,s_A),(S_B,D_B,s_B) in zip(edges,edges[1:],table,table[1:]):
        margin=slab_test(a,b,S_A,S_B,D_A,D_B,s_A,s_B)
        assert margin>enclose(Q(1,400)), (a,b,margin)
        print(a,b,"L1 tube exclusion margin",float(margin),flush=True)


if __name__=="__main__":
    main()
