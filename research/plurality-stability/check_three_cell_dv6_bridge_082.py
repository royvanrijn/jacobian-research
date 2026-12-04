"""Prove a complete rate bridge for an intermediate DV6 amplitude strip."""
import argparse
import json
from fractions import Fraction
from itertools import combinations
from math import factorial, isqrt
from multiprocessing import Pool
from pathlib import Path

from flint import arb, ctx

from check_three_cell_dv6_joint_cells import chord_max, convex_amplitude_bound, rat
from check_three_cell_dv6_rate_chord import anchor_price, evaluate
from check_three_cell_dv6_matched_psd import PROJECTION, verify

HERE = Path(__file__).parent
ROWS_LOW = HERE / "three_cell_dv6_matched_psd_806_rows.json.xz"
ROWS_HIGH = HERE / "three_cell_dv6_matched_psd_82_rows.json.xz"

ANCHORS = (
    ("801/1000", "92/125", "233/1000", ROWS_LOW),
    ("807/1000", "29/40", "51/200", ROWS_LOW),
    ("813/1000", "783/1000", "107/500", ROWS_HIGH),
    ("817/1000", "763/1000", "59/250", ROWS_HIGH),
    ("41/50", "94/125", "249/1000", ROWS_HIGH),
)
PHIS = (30, 45, 60, 75, 90)
A0 = Fraction(3,10)
DERIVATIVES = {
    "801/1000": (221, 62),
    "807/1000": (238, 67),
    "813/1000": (250, 70),
    "817/1000": (260, 73),
}
INTERPOLATION = Fraction(93,10000)


def verify_common_cost():
    """Bound the diagonal truncation on the annulus between the two cutoffs."""
    ctx.prec = 100
    xlo = 49*rat(ANCHORS[0][0])**2/(1-rat(ANCHORS[0][0])**2)
    xhi = 64*rat(ANCHORS[-1][0])**2/(1-rat(ANCHORS[-1][0])**2)
    assert xlo > 80 and xhi < 132

    x = arb(80)
    hd3 = (3*(1+1/x)/(arb.pi()*(arb.pi()*x).sqrt())+
           (-x/4).exp()/(arb.pi()*x).sqrt()+(-x).exp()+
           (arb.pi()*x).sqrt()*(-3*x/4).exp())
    assert hd3 < rat("61/1000")

    x = arb(132)
    omitted = arb(0)
    for n in (337, 338):
        ratio = 2*x/(n+1)
        assert x<n/2 and ratio < 1
        coefficient = (-x).exp()*(2*x.sqrt())**n*(1+arb(n)/2).gamma()/factorial(n)
        omitted += coefficient/(1-ratio)
    assert omitted < rat("59/1000")
    assert arb(1)-hd3-omitted > rat("641/1000")
    print("common lower cost: HD3", hd3.upper(), "diagonal tail", omitted.upper(), flush=True)


def verify_rates():
    verify_common_cost()
    for (lo,_,_,_),(hi,_,_,_) in zip(ANCHORS[:-1],ANCHORS[1:],strict=True):
        m,c,_ = evaluate(lo,hi,K=336,segments=16)
        mcap,ccap=DERIVATIVES[lo]
        assert m < mcap and c < ccap
        print("rate derivatives",lo,hi,m,c,flush=True)


def replay_prices(workers):
    rec = json.loads(PROJECTION.read_text())
    equatorial = [d for d in rec.pop("supports") if d["theta"] == 90]
    directions = {d["phi"]: d for d in equatorial}
    assert len(equatorial)==5 and sorted(directions)==list(PHIS)
    assert (rec["J"],rec["N"],rec["den"],rec["alpha"],rec["tail_cut"]) == (
        14,12,2**40,"3/10",6
    )
    assert all(type(d["lambda_num"]) is int and d["lambda_num"]>=0 and
               len(d["xi"])==3 and all(type(v) is int for v in d["xi"])
               for d in equatorial)
    inputs = [(r,{**rec,**directions[phi]}) for r,_,_,_ in ANCHORS for phi in PHIS]
    with Pool(workers) as pool:
        out = {r:{} for r,_,_,_ in ANCHORS}
        for rate,theta,phi,mantissa,exp in pool.imap_unordered(anchor_price,inputs):
            assert theta==90
            out[rate][str(phi)] = [mantissa,exp]
    assert all(len(prices)==5 for prices in out.values())
    print("verified equatorial anchor prices",sum(map(len,out.values())),flush=True)
    return out


def represented_fraction(value):
    m,e=value
    return Fraction(m)*Fraction(2)**e


def upper_fraction(value):
    return represented_fraction(tuple(map(int,value.upper().man_exp())))


def standard_norm2(halfspaces, caps):
    """Exact planar vertex test in the standard-label wedge."""
    grid=2**24
    rows=[]
    for p,(x,y) in halfspaces.items():
        u=caps[p]*grid
        floor=(u.numerator+u.denominator-1)//u.denominator
        rows.append((x,y,floor+2))
    rows.extend(((5,0,6),(0,5,6),(-1,0,0),(isqrt(grid*grid//3),-grid,0)))
    best=Fraction(0)
    count=0
    for (a,b,c),(d,e,f) in combinations(rows,2):
        det=a*e-b*d
        if not det:
            continue
        x,y=c*e-b*f,a*f-c*d
        if det<0:
            det,x,y=-det,-x,-y
        if any(u*x+v*y>w*det for u,v,w in rows):
            continue
        count+=1
        best=max(best,Fraction(x*x+y*y,det*det))
    assert count>0
    return best


def standard_halfspaces(pnorm):
    assert pnorm < Fraction(6,5)
    grid=2**24
    normals={}
    for phi in PHIS:
        alpha=arb(phi)*arb.pi()/180
        u,v=alpha.cos()*grid,alpha.sin()*grid
        a,b=round(float(u.mid())),round(float(v.mid()))
        assert abs(u-a)<1 and abs(v-b)<1
        normals[phi]=(a,b)
    return normals


def cells(prices):
    """Check all closed cells, preserving the shared neighboring rate chord."""
    rec=json.loads(PROJECTION.read_text())
    directions={d["phi"]:d for d in rec["supports"] if d["theta"]==90}
    pnorm=(sum((arb(v)/rec["den"])**2 for v in rec["standard"])).sqrt()
    pnorm=upper_fraction(pnorm)
    halfspaces=standard_halfspaces(pnorm)
    lower=Fraction(259,1000)
    upper=Fraction(339,1000)
    subdivisions=24
    worst=Fraction(0)
    count=0
    for (lo,kl,gl,_),(hi,ku,gu,_) in zip(ANCHORS[:-1],ANCHORS[1:],strict=True):
        step=Fraction(hi)-Fraction(lo)
        m_second,c_second=DERIVATIVES[lo]
        kl,gl,ku,gu=map(Fraction,(kl,gl,ku,gu))
        subgroup=Fraction(0)
        for ri in range(subdivisions):
            r0,r1=Fraction(ri,subdivisions),Fraction(ri+1,subdivisions)
            tstar=max(r0,min(r1,Fraction(1,2)))
            curve_weight=step**2*tstar*(1-tstar)/2
            for ai in range(subdivisions):
                alo=lower+(upper-lower)*ai/subdivisions
                ahi=lower+(upper-lower)*(ai+1)/subdivisions
                caps={}
                for phi in PHIS:
                    lm=Fraction(directions[phi]["lambda_num"],rec["den"])
                    il=represented_fraction(prices[lo][str(phi)])
                    iu=represented_fraction(prices[hi][str(phi)])
                    # The 48-degree priced cost has the same positive derivative bound.
                    coeff=(pnorm*m_second/A0+lm*c_second/A0**2)*step**2/2
                    integral=chord_max(il,iu,coeff,r0,r1)
                    caps[phi]=convex_amplitude_bound(lm,integral,A0,alo,ahi)
                q2=standard_norm2(halfspaces,caps)
                k0,k1=kl+gl*q2,ku+gu*q2
                mid=(alo+ahi)/2
                assert mid > m_second*curve_weight
                test=min(A0,(mid**2+INTERPOLATION*A0**2+c_second*curve_weight)/
                             (mid-m_second*curve_weight))
                curvature=2*m_second/test+c_second/test**2
                joined=chord_max(k0,k1,curvature*step**2/2,r0,r1)
                amp_error=max((a/test-1)**2 for a in (alo,ahi))
                extra=INTERPOLATION*((A0/test)**2-1)
                bound=joined+amp_error+extra
                subgroup=max(subgroup,bound)
                assert bound < Fraction(99931,100000), (lo,hi,alo,ahi,bound)
                count+=1
        print("bridge rate slab",lo,hi,"worst",rat(subgroup).upper(),flush=True)
        worst=max(worst,subgroup)
    assert count==4*subdivisions**2
    print("complete amplitude strip",lower,upper,"cells",count,
          "worst",rat(worst).upper(),flush=True)
    return worst


def verify_matrix_anchors(workers):
    for anchor,k,g,rows in ANCHORS:
        result=verify(rows=rows,exact_rate=anchor,kappa=k,gamma_trivial="0",
                      gamma_standard=g,workers=workers)
        assert result["rate"]==anchor
        assert result["interpolation"]<rat(INTERPOLATION)
        print("verified bridge anchor",anchor,result,flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=6)
    args=parser.parse_args()
    verify_rates()
    verify_matrix_anchors(args.workers)
    cells(replay_prices(args.workers))


if __name__ == "__main__":
    main()
