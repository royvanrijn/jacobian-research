"""Directed fixed-head obstruction for a large radial diagonal share at .920."""

import argparse
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import json

from flint import arb,ctx
from check_three_cell_d900_joint_moment_0920 import R
from check_three_cell_d900_single_price_obstruction_0920 import head,head_edges
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_sharp_angular_diagonal import sharp_rows

DATA=Path(__file__).with_name("three_cell_d900_width_graph_obstruction_0920.json")

def radial_variance(edges,var):
    ends=[-enclose(e).log() for e in edges[:-1]]+[None]
    coeff=sharp_rows(R,True)
    result=arb(0)
    for (a0,b0),var0 in zip(zip(ends,ends[1:]),var,strict=True):
        if not var0:
            continue
        for lo,hi,value,near in coeff:
            ao=enclose(lo)
            bo=enclose(hi) if hi is not None else None
            if (bo is not None and a0>=bo) or (b0 is not None and ao>=b0):
                continue
            # Enclose the intersection endpoints even when the endpoint
            # balls overlap. Comparisons above skip only disjoint panels.
            a=max(a0.lower(),ao.lower()).union(max(a0.upper(),ao.upper()))
            if b0 is not None and bo is not None:
                b=min(b0.lower(),bo.lower()).union(min(b0.upper(),bo.upper()))
            else:
                b=b0 if bo is None else bo
            if near:
                alpha=arb(3)/2
                mass=a.gamma_upper(alpha)-(b.gamma_upper(alpha) if b is not None else 0)
            else:
                mass=(-a).exp()-((-b).exp() if b is not None else 0)
            result+=enclose(var0)*value*mass.nonnegative_part()
    return result

def angular_value(edges,reps,n_max):
    # The mean Fourier amplitudes give the mixed arc energy. The same
    # positive expansion with the panel phase variances gives the exact
    # diagonal angular cost omitted by the Laplacian tangent relaxation.
    rr=enclose(R)
    d=1-rr**2
    phase=[]
    vartot=[]
    pi=arb.pi()
    for m in range(n_max+1):
        means=[]
        local=[]
        for row in reps:
            if m:
                scaled=[(w,tuple(arb.sin_pi(m*v)/(m*pi)for v in u))for w,u in row]
            else:
                scaled=row
            mu=tuple(sum(w*u[i]for w,u in scaled)for i in range(3))
            nu=sum(w*sum((a-b)**2 for a,b in zip(u,mu,strict=True)) for w,u in scaled)
            means.append(mu)
            local.append(nu)
        phase.append(tuple(zip(*means,strict=True)))
        vartot.append(local)
    ts=[-enclose(e).log()/d for e in edges[1:-1]]
    total=arb(0)
    variance=arb(0)
    for n in range(n_max+1):
        alpha=1+arb(n)/2
        g=alpha.gamma()
        T=[arb(1),*(t.gamma_upper(alpha)/g for t in ts),arb(0)]
        p=[a-b for a,b in zip(T,T[1:])]
        co=d*rr**n*g*g
        for m in range(n%2,n+1,2):
            a,b=(n-m)//2,(n+m)//2
            normalization=co*(2 if m else 1)/(factorial(a)*factorial(b))
            moments=[sum(q*z for q,z in zip(p,u,strict=True))for u in phase[m]]
            total+=normalization*sum(z*z for z in moments)
            if m:
                variance+=normalization*sum(q*z for q,z in zip(p,vartot[m],strict=True))
    stable=arb(1)/3+3*((-rr).acos()**2-(rr/2).acos()**2)/(4*pi*pi)
    return total-stable,variance

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=DATA)
    args=parser.parse_args()
    data=json.loads(args.input.read_text())
    assert Q(data["rate"])==R and Q(data["c_min"])==Q(".89")
    ctx.prec=250
    e=tuple(map(Q,data["edges"]))
    assert e[0]==1 and e[-1]==0 and all(a>b for a,b in zip(e,e[1:]))
    w=tuple(a-b for a,b in zip(e,e[1:]))
    laws=[tuple((Q(p),tuple(map(Q,u)))for p,u in current)for current in data["laws"]]
    assert len(laws)==len(w)
    assert all(r and sum(p for p,u in r)==1 for r in laws)
    assert all(p>0 and len(u)==3 and min(u)>0 and sum(u)==1 for r in laws for p,u in r)
    means=[tuple(sum(p*u[i]for p,u in r)for i in range(3))for r in laws]
    assert all(sum(a*b for a,b in zip(w,col,strict=True))==Q(1,3)
               for col in zip(*means,strict=True))
    B=head(means,head_edges(e))
    for a,l,u in zip(B,(".172",".166",".129",".160"),(".201",".196",".130",".162"),strict=True):
        assert enclose(Q(l))<a<enclose(Q(u))
    print("exact mean head", B,flush=True)
    var=[sum(p*sum((a-b)**2 for a,b in zip(u,v,strict=True))for p,u in r)
         for r,v in zip(laws,means,strict=True)]
    D=radial_variance(e,var)
    assert D>enclose(Q(".05989"))
    print("directed radial variance",D.str(12),flush=True)
    reps=[tuple((enclose(w),tuple(map(enclose,u)))for w,u in r)for r in laws]
    assert data["order"]==180
    gain,V=angular_value(e,reps,data["order"])
    total=gain+V+enclose(Q(data["c_min"]))*D
    assert total>enclose(Q(".00018")),total

    polar_tail=enclose((1+R)*R**(data["order"]+1))
    assert gain+polar_tail<enclose(Q("-.137")),gain
    print("directed mixed gain",gain.str(12),"angular variance lower",V.str(12),
          "width-graph obstruction for c>=.89 >",total.lower().str(12),flush=True)
    # A full first-order radial/laplacian tangent optimizes over g and h at
    # the exact head. Replacing the radial head-plus-tail by the exact row
    # costs at most e times their mean radial square in the upper direction.
    balanced_square=[sum((q-Q(1,3))**2 for q in row)for row in means]
    radial_tail=enclose(Q("1559657/5000000000"))*radial_variance(e,balanced_square)
    alpha=enclose(1-R*R)
    paid=gain+(1-alpha)*V+D+polar_tail+radial_tail
    assert paid<enclose(Q("-.0061"))
    print("same width law after all-mode angular extraction, all c<1, upper",
          paid.upper().str(12),flush=True)

if __name__=="__main__":
    main()
