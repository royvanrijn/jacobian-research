"""Directed replay of clipped polar cycle neighborhoods for all grid orbits."""

from argparse import ArgumentParser
from fractions import Fraction
from functools import lru_cache
import json
import lzma
from pathlib import Path

from flint import arb,ctx
from check_three_cell_joint_winner_cycles import (
    all_representatives, analytic_controls, directed_panel_head, hermites, mehler, probes,
)


def A(x):
    q=Fraction(str(x))
    return arb(q.numerator)/q.denominator


def polar_centers():
    split=(2*arb(2).log()).sqrt()
    cuts=(arb(0),split,arb(17)/5)
    fractions=tuple(arb(n)/40 for n in (1,6,20,34,39))
    out=[(lo+(hi-lo)*m,arb(k)+n,6*a+k)
         for a,(lo,hi) in enumerate(zip(cuts[:-1],cuts[1:],strict=True))
         for k in range(6) for m in fractions for n in fractions]
    out.extend(((arb(3)/2500,arb(3)/2,1),(arb(1)/8,arb(401)/200,2)))
    return out,split


def guaranteed_polar_mass(h,r,phase,panel,split):
    cap=(r+3*h/5)
    lower=arb(0) if panel<6 else split
    rlo=max(lower.upper(),(r-3*h/5).upper())
    rhi=cap.lower() if panel>=6 else min(split.lower(),cap.lower())
    angular=12*h/(5*arb.pi()*cap)
    alo=max(arb(panel%6),(phase-angular).upper())
    ahi=min(arb(panel%6+1),(phase+angular).lower())
    assert rhi>rlo and ahi>alo
    return (ahi-alo)/6*((-rlo**2/2).exp()-(-rhi**2/2).exp())


def conical_gap(lower,b,tau):
    eps=arb(2)/5 if lower<arb("0.93") else arb(1)/4
    c=eps.cos()
    assert c>b
    dmin=1-b*b
    dmax=1-lower*lower
    p=(-arb(1)/8).exp()-(-arb(1)/2).exp()
    angular=eps**2/(4*arb.pi()**2)
    prefactor=(-b*b/(8*dmin)).exp()/dmax
    gap=angular*p*p*prefactor*(1-(-lower/(4*dmax)*(c-arb(1)/2)).exp())
    assert gap > 2*tau
    print("Non-simplex conical gap",gap.lower(),flush=True)
    return gap.lower()


def replay(key,record,complete):
    r0=A(key)
    degree=record["degree"]
    tau=A(record["tau"])
    rate_step=A(record["rate_step"])
    target = (24,Fraction(1,10_000)) if key=="0.90" else (48,Fraction(1,50_000))
    assert Fraction(str(record["rate_step"])) == Fraction(1,50_000)
    assert (degree,Fraction(str(record["tau"]))) == target
    b=r0+rate_step
    lo=r0-rate_step
    d=1-b*b
    L=b*(2/arb.pi()).sqrt()/d.sqrt()
    conical_gap(lo,b,tau)
    points=probes()
    polar,split=polar_centers()
    terms,panels=directed_panel_head(degree)

    @lru_cache(maxsize=None)
    def frame(idx):
        x,y=points[idx]
        Hx,Hy=hermites(degree,x),hermites(degree,y)
        return tuple(r0**(i+j)*Hx[i]*Hy[j] for i,j in terms)

    @lru_cache(maxsize=None)
    def cycle(x,y):
        X,Y=points[x],points[y]
        Rx,Ry=polar[x][0],polar[y][0]
        delta=tuple(a-b for a,b in zip(frame(x),frame(y),strict=True))
        tail=(mehler(r0*r0,X,X)+mehler(r0*r0,Y,Y)-2*mehler(r0*r0,X,Y)-
              sum(z*z for z in delta))
        norm=max(arb(0),tail.upper()).sqrt().upper()
        R=max(Rx.upper(),Ry.upper())
        sep=sum((a-c)**2 for a,c in zip(X,Y,strict=True)).sqrt()
        factor=min(arb(1),((R+1/(arb(1).exp()*d).sqrt())*sep).upper())
        mis=2*tau*(R*R/2).exp()/d*factor
        rate=rate_step*((Rx+Ry)*(2/arb.pi()).sqrt()/d.sqrt()+8*b/(d*arb(1).exp()))
        return delta,norm,(mis+rate).upper()

    seen=set()
    worst=arb(1)
    min_mass=arb(1)
    for labels,pair,x,y,hx,hy in record["rows"]:
        labels=tuple(labels)
        assert labels in complete and labels not in seen
        seen.add(labels)
        i,j=pair
        assert i!=j and labels[polar[x][2]]==i and labels[polar[y][2]]==j
        hx,hy=arb(hx)/10**7,arb(hy)/10**7
        mx=guaranteed_polar_mass(hx,*polar[x],split)
        my=guaranteed_polar_mass(hy,*polar[y],split)
        assert mx>tau and my>tau
        min_mass=min(min_mass,mx.lower(),my.lower())
        coeff=[arb(0)]*len(terms)
        for k,l in enumerate(labels):
            a=(l==j)-(l==i)
            if a:
                coeff=[v+a*m for v,m in zip(coeff,panels[k],strict=True)]
        s2=sum(v*v for v in coeff)
        norm=max(arb(0),(arb(2)/3-s2).upper()).sqrt().upper()
        delta,sigma,charge=cycle(x,y)
        M=sum(a*b for a,b in zip(delta,coeff,strict=True))-norm*sigma
        margin=M-charge-L*(hx+hy)
        if not margin>0:
            raise ValueError(f"{key} robust witness {labels} failed: {margin}")
        worst=min(worst,margin.lower())
    assert seen==complete
    print("Rate",key,"degree",degree,"orbits",len(seen),"tau",tau,
          "minimum witness mass",min_mass,"minimum robust margin",worst,flush=True)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("receipt", nargs="?", type=Path,
                        default=Path(__file__).with_name(
                            "three_cell_robust_winner_neighborhoods_verification.json.xz"))
    args=parser.parse_args()
    ctx.prec=256
    if args.receipt.suffix == ".xz":
        with lzma.open(args.receipt, "rt") as witness_file:
            data = json.load(witness_file)
    else:
        data = json.loads(args.receipt.read_text())
    complete={x for x in all_representatives() if x[:6]!=x[6:]}
    controls=analytic_controls()
    assert all(x[:6]==x[6:] for x in controls)
    assert len(complete)==538 and len(all_representatives())-len(complete)==5
    assert set(data)=={"0.90","0.95"}
    for key in ("0.90","0.95"):
        replay(key,data[key],complete)


if __name__=="__main__":
    main()
