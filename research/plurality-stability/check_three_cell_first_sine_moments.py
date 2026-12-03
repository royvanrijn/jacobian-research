"""Verify a first-slack bound using scalar sine moment majorants."""
from fractions import Fraction
from functools import lru_cache
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from flint import arb, ctx


CLAIMS = (
    ("1/2", "93/500", "22/25"),
    ("43/100", "51/250", "3/4"),
    ("19/50", "93/500", "39/50"),
    ("37/100", "9/50", "17/20"),
    ("8/25", "43/250", "47/50"),
    ("3/10", "37/250", "103/100"),
    ("73/250", "4/25", "93/100"),
    ("7/25", "67/500", "28/25"),
    ("27/100", "17/125", "119/100"),
    ("13/50", "3/20", "27/25"),
    ("31/125", "13/100", "13/10"),
    ("119/500", "71/500", "121/100"),
    ("221/1000", "123/1000", "37/25"),
    ("101/500", "14/125", "38/25"),
    ("9/50", "11/100", "171/100"),
    ("22/125", "103/1000", "7/4"),
    ("147/1000", "12/125", "37/20"),
    ("61/500", "89/1000", "97/50"),
    ("27/250", "81/1000", "203/100"),
    ("1/10", "2/25", "41/20"),
    ("19/200", "37/500", "103/50"),
    ("2/25", "17/250", "21/10"),
)
RECEIPT = Path(__file__).with_name("three_cell_first_sine_moments_verification.json")

def enclose(a):
    return arb(a.numerator)/a.denominator

def hull(bounds):
    return enclose(bounds[0]).union(enclose(bounds[1]))

def clip(x,low,high):
    a=max(x.lower(),low)
    b=min(x.upper(),high)
    return a.union(b) if a<=b else None

def certify(raw_cap, mean_cap, required, budget=2_000_000):
    """Cover the sorted means, normalized coordinate variances and total variance."""
    ctx.prec=96
    zero=arb(0)
    one=arb(1)
    third=one/3
    two_thirds=2*third
    pi=arb.pi()
    rr=enclose(raw_cap)
    mm=enclose(mean_cap)
    q=enclose(required)
    goal=q+arb(11)/4
    sine=arb(3).sqrt()/2
    b_mid=arb.pi()/2
    c_mid=9*(sine-arb.pi()/6)
    alpha=2*sine*c_mid-arb(11)/4
    beta=2*b_mid*c_mid/arb(6).sqrt()
    gamma=c_mid**2/2
    d=b_mid*b_mid-arb(5)/4
    radius=(two_thirds.sqrt()*mm).upper()
    mmin=(third-radius).lower()
    mmax=(third+radius).upper()
    if not (0<mmin<mmax<1):
        raise ValueError("The mean cap must keep the simplex means in (0,1)")
    def curvature(x):
        return ((pi*x).sin()-pi*x*(pi*x).cos())/x**2

    @lru_cache(maxsize=100000)
    def mean_data(x,y):
        m0,m1=map(hull,(x,y))
        m2=clip(1-m0-m1,mmin,min(mmax,m1.upper()))
        if m2 is None:
            return None
        m1=clip(m1,m2.lower(),m0.upper())
        if m1 is None:
            return None
        m0=clip(m0,m1.lower(),mmax)
        if m0 is None:
            return None
        mu2=sum((v-third)**2 for v in (m0,m1,m2))
        if mu2.lower()>mm**2:
            return None
        vcap=(rr-max(zero,mu2.lower())).upper()
        if vcap <= 0:
            return None
        data=[]
        s2_upper=zero
        for v in (m0,m1,m2):
            lo,hi=v.lower(),v.upper()
            sine=(pi*v).sin()
            s=sine.lower()
            s2_upper+=min(one,sine.upper())**2
            c=(4*v*(1-v))
            c_upper=min(one,c.upper())
            b=min(curvature(t).lower() for t in (lo,hi,1-lo,1-hi))
            center=v.mid()
            width=max((center-lo).upper(),(hi-center).upper())
            cs=4*center*(1-center)
            hh=cs**2-(pi*center).sin()**2
            dh=8*cs*(1-2*center)-pi*(2*pi*center).sin()
            excess=max(zero,min((c_upper**2-s**2).upper(),
                                (hh+abs(dh)*width+(16+pi**2)*width**2).upper()))
            data.append((s,b,c.lower(),excess,(c_upper/4).upper()))
        center=(m0.mid(),m1.mid(),1-m0.mid()-m1.mid())
        errors=(m0-center[0],m1-center[1])
        gradient=[-pi*(2*pi*x).sin()-3*(x-third) for x in center]
        at_center=arb(9)/4-sum((pi*x).sin()**2+3*(x-third)**2/2 for x in center)
        lower=at_center+sum((gradient[i]-gradient[2])*errors[i] for i in range(2))
        relative_squared=sum(abs(x).upper()**2 for x in (*errors,-sum(errors)))
        lower-=(pi**2+arb(3)/2)*relative_squared
        diagonal=max(zero,(arb(9)/4-s2_upper-3*mu2.upper()/2).lower(),lower.lower())
        return data,diagonal,vcap,max(zero,mu2.lower()),min((mm**2).upper(),mu2.upper())

    def verifies(box):
        p=mean_data(*box[:2])
        if p is None:
            return True
        data,diagonal,vcap,mu_lower,mu_upper=p
        v_lo,v_hi=map(enclose,box[4])
        vlo=v_lo.lower()
        vhi=min(v_hi.upper(),vcap)
        if vhi<=0 or vlo>vhi:
            return True
        raw_lo=(vlo+mu_lower).lower()
        raw_hi=min(rr.upper(),(vhi+mu_upper).upper())
        if raw_lo>raw_hi:
            return True
        def purity_gain(r):
            return arb(9)/4-8*(two_thirds-r)**2-(arb(11)/4+q)*r
        if purity_gain(raw_lo)>0 and purity_gain(raw_hi)>0:
            return True
        d_mu=min(zero,(q-d).lower())*mu_upper+max(zero,(q-d).lower())*mu_lower
        def affine_gain(r):
            return (alpha-beta*mu_upper.sqrt()-q)*r-gamma*r**2+d_mu
        if affine_gain(raw_lo)>0 and affine_gain(raw_hi)>0:
            return True
        e0,e1=map(hull,box[2:4])
        e2=clip(1-e0-e1,zero,two_thirds.upper())
        if e2 is None:
            return True
        if sum((e-third)**2 for e in (e0,e1,e2)).lower()>arb(1)/6:
            return True
        pieces=[]
        for (s,b,c,excess,cap),e in zip(data,(e0,e1,e2),strict=True):
            lo=max(zero,e.lower())
            hi=min(two_thirds.upper(),e.upper())
            if vlo>0:
                hi=min(hi,(cap/vlo).upper())
            if lo>hi:
                return True
            if lo>0:
                vhi=min(vhi,(cap/lo).upper())
                if vlo>vhi:
                    return True
            pieces.append((s,b,c,excess,lo,hi))
        curves=[]
        for s,b,c,excess,lo,hi in pieces:
            slopes=[((2*s*b-vhi*b*b*(lo+hi)).lower(), (vhi*b*b*lo*hi).lower())]
            if vlo>0:
                slopes.append(((8*c-16*vhi*(lo+hi)).lower(),
                               (16*vhi*lo*hi-excess/vlo).lower()))
            curves.append((lo,hi,slopes))
        g=(diagonal/vhi).lower()
        for price in (a for _,_,slopes in curves for a,_ in slopes):
            total=price+g
            for lo,hi,slopes in curves:
                support=max(min(((a-price)*lo+d).lower(),((a-price)*hi+d).lower())
                            for a,d in slopes)
                if len(slopes)==2:
                    (a0,d0),(a1,d1)=sorted(slopes,key=lambda item:item[0])
                    if a0<price<a1:
                        mix=(price-a0)/(a1-a0)
                        support=max(support,((1-mix)*d0+mix*d1).lower())
                total+=support
            if total>goal:
                return True
        return False

    endpoint=lambda x:Fraction(int(x.unique_fmpz()),10000)
    left=endpoint((10000*mmin).floor())
    right=endpoint((10000*mmax).ceil())
    stack=[((Fraction(1,3),right),(left,right),(Fraction(0),Fraction(2,3)),
            (Fraction(0),Fraction(2,3)),(Fraction(0),raw_cap))]
    checked=0
    while stack:
        box=stack.pop()
        checked+=1
        if verifies(box):
            continue
        widths=[(b-a)*s for (a,b),s in zip(box,(5,5,1,1,2),strict=True)]
        j=max(range(len(box)),key=widths.__getitem__)
        if checked>=budget or widths[j]<Fraction(1,65536):
            raise ValueError(f"Unresolved normalized moment box {box}")
        a,b=box[j]
        mid=(a+b)/2
        stack.append((*box[:j],(a,mid),*box[j+1:]))
        stack.append((*box[:j],(mid,b),*box[j+1:]))
    return checked


def replay_claim(claim):
    checked = certify(*map(Fraction, claim))
    return {"raw": claim[0], "mean": claim[1], "gain": claim[2], "boxes": checked}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write-receipt", action="store_true")
    mode.add_argument("--probe", nargs=3, metavar=("RAW", "MEAN", "GAIN"))
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.probe:
        print(json.dumps(replay_claim(args.probe)))
        return
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        records = list(pool.map(replay_claim, CLAIMS))
    if args.write_receipt:
        RECEIPT.write_text(json.dumps(records, indent=2) + "\n")
    elif records != json.loads(RECEIPT.read_text()):
        raise ValueError("The directed moment cover differs from the retained receipt")
    print(json.dumps(records))


if __name__ == "__main__":
    main()
