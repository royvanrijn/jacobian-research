"""Cover a larger frozen modal band using paired Taylor kernels."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_clipped_reference_comparison as cr
import check_three_cell_priced_modal_cover as priced
import check_three_cell_profile_sensitive_cover as previous
from check_three_cell_flat_row_spectral import flat_row_lower

RATE=Fraction(39,50)
DY=Fraction(1,16)
LIMIT=12
STEPS=24
QDEN=128
PDEN=2**24
REFERENCE_CAP=Fraction(17,5)
A_MIN=Fraction(23,200)
A_MAX=Fraction(29,200)
ETA=Fraction(89,200)
EPSILON=Fraction(3,10)
MARGIN=Fraction(9,10**5)
BAND=(Fraction(779935,10**6),Fraction(780065,10**6))
ABSOLUTE_CAP=8
RECEIPT=Path(__file__).with_name("three_cell_paired_taylor_cover_verification.json.xz")


def reference_cap(reference,row,perron):
    ctx.prec=120
    r=cr.enclose(RATE)
    d=1-r*r
    k=r*r
    h=cr.enclose(DY)
    steps=STEPS
    count=int(Fraction(LIMIT)/DY)
    last=int(Fraction(8)/DY)
    if count*DY!=LIMIT or last*DY!=8 or len(reference)%last:
        raise ValueError("Reference panels do not align with the Hessian panels")
    if len(perron)!=3 or not all(
        len(p)==count and all(type(x) is int and x>0 for x in p) for p in perron
    ):
        raise ValueError("Invalid positive trial for the Hessian bound")
    if not flat_row_lower(r*10)>arb(11)/25:
        raise ValueError("The exterior row is not certified at the new rate")
    Q=row
    mass=[]
    weights=[]
    volume=[]
    coords=[]
    for i in range(count):
        a,b=i*h,(i+1)*h
        x=a.union(b).nonnegative_part()
        vol=((-d*a*a).exp()-(-d*b*b).exp())/d
        volume.append(vol)
        coords.append((a,b))
        if i*DY>=10:
            mass.append((vol*25/11).upper())
            weights.append(arb(11)/25)
            continue
        assert (i+1)*DY<=10
        integ=arb(0)
        ref_max=arb(0)
        step=h/8
        for j in range(8):
            lo=a+j*step
            y=lo.union(lo+step).nonnegative_part()
            integ+=(8*((2*k-1)*y*y).exp()/Q(y)).upper()*step
            ref_max=max(ref_max,cr.polynomial_weight(Q,k,y).upper())
        mass.append(integ.upper())
        weights.append(ref_max)
    cosplus=[[],]
    cosminus=[[],]
    for a in range(0,QDEN+1):
        up,down=[],[]
        for j in range(steps):
            u=arb(j)/steps
            up.append((r*(arb.pi()*u*a/QDEN).cos()).upper())
            down.append((r*(arb.pi()*(1-u+u*a/QDEN)).cos()).lower())
        cosplus.append(up)
        cosminus.append(down)
    omega=[arb(2*j+1)/(2*steps*steps) for j in range(steps)]
    norm_upper=[]
    for label in range(3):
        q=[]
        stride=len(reference)//last
        for j in range(last):
            samples=[p[label] for p in reference[j*stride:(j+1)*stride]]
            lo=min(samples)*QDEN//PDEN
            hi=-((-max(samples)*QDEN)//PDEN)
            q.append((lo,hi))
        q+= [(QDEN//3,(QDEN+2)//3)]*(count-last)
        U=[[arb(0)]*count for _ in range(count)]
        D=[arb(0) for _ in range(count)]
        for i,(a,b) in enumerate(coords):
            for j in range(i+1):
                c,e=coords[j]
                qlo,qhi=q[i]
                plo,phi=q[j]
                m=min(qlo+plo,2*QDEN-qhi-phi,QDEN)
                diff=max(qhi-plo,phi-qlo)
                fixed_upper=-k*max(arb(0),a-e,c-b)**2
                fixed_lower=-k*max(abs(a-e),abs(c-b))**2
                product_lo=2*a*c
                product_hi=2*b*e
                def kernel(alpha,upper_):
                    w=alpha-k
                    if upper_:
                        return (fixed_upper+max((w*product_lo).upper(),(w*product_hi).upper())).exp()
                    return (fixed_lower+min((w*product_lo).lower(),(w*product_hi).lower())).exp()
                mixed=arb(0)
                diag=arb(0)
                for u,v,weight in zip(cosplus[m+1],cosminus[diff+1],omega):
                    high=kernel(u,True)
                    gain=max(arb(0),(kernel(v,False)-high).lower())
                    mixed+=d*weight*(2*high+gain)
                    diag+=d*weight*gain
                mij=(mixed*(mass[i]*mass[j]).sqrt()).upper()
                U[i][j]=U[j][i]=mij
                D[i]+=(diag*volume[j]/weights[i]).lower()
                if j!=i:
                    D[j]+=(diag*volume[i]/weights[j]).lower()
        raw=perron[label]
        cap=max((sum(v*t for v,t in zip(row,raw))/raw[i]-D[i]).upper()
                for i,row in enumerate(U))
        norm_upper.append(cap)
    # Interior kernels are dominated by the absolute mixed kernel. The exterior
    # block is bounded by the trace, and PSD of K_ea gives the cross estimate.
    outer=d*(25/11)*(-(1-r)**2*LIMIT**2).exp()/(1-r)**2
    global_cap=arb(8)
    C=max(norm_upper)
    total=(C+outer+((C-outer)**2+4*global_cap*outer).sqrt())/2
    if not total < cr.enclose(REFERENCE_CAP):
        raise ValueError(f"Unverified reference-sensitive Hessian cap {total}")
    return total.upper()



def pins():
    paths=(Path(__file__),Path(previous.__file__),previous.RECEIPT)
    return previous.pins() | {p.name:sha256(p.read_bytes()).hexdigest() for p in paths}


def evaluate(witness):
    ctx.prec=120
    with patch.object(cr,"RATE",RATE):
        normalized=cr.normalized_trial(witness["trial"])
    row,*_,moments=normalized
    pivot,tail,trace=previous.absolute_cap(row,moments)
    caps=[]
    with patch.multiple(priced,A_MIN=A_MIN,A_MAX=A_MAX,
                        ETA=ETA,RATE=RATE,MARGIN=MARGIN,EPSILON=EPSILON), \
         patch.object(cr,"normalized_trial",lambda _:normalized), \
         patch.object(cr,"hessian_cap",lambda *_:(
             cr.enclose(REFERENCE_CAP),pivot,tail,trace)):
        quad=priced.PolarQuadrature()
        # The derivative tail always uses the absolute kernel.
        quad.error_gradient=2*(quad.omit*ABSOLUTE_CAP).upper().sqrt()
        bounds=[]
        for item in witness["references"]:
            seed=item["seed"]
            c,pi=quad.priced_bound(seed)
            caps.append(str(reference_cap(seed["ref"],row,item["perron"])))
            bounds.append((c,pi))
        margin,leaves=priced.verify_boxes(bounds,quad.lambda_value)
    r_hi=Fraction(781,1000)
    if not BAND[0] <= RATE <= BAND[1] < r_hi:
        raise ValueError("Invalid frozen band")
    slope=Fraction(8,3)*r_hi**3
    gap=-margin-cr.enclose(slope*max(RATE-BAND[0],BAND[1]-RATE))
    if not gap > arb(7)/10**6:
        raise ValueError("Inconclusive margin throughout the correlation band")
    return dict(
        rate=str(RATE),band=list(map(str,BAND)),
        amplitudes=list(map(str,(A_MIN,A_MAX))),eta=str(ETA),
        witness=witness,source_sha256=pins(),
        caps=caps,absolute_tail=str(tail),absolute_pivot=str(pivot),
        bounds=[str(c) for c,_ in bounds],margin=str(margin),
        band_gap=str(gap.lower()),leaves=leaves,
    )


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    action=parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--certify",nargs=2,type=Path,metavar=("INPUTS","OUTPUT"))
    action.add_argument("--verify",nargs="?",const=RECEIPT,type=Path,metavar="RECEIPT")
    args=parser.parse_args()
    if args.verify:
        with lzma.open(args.verify,"rt",encoding="utf-8") as handle:
            retained=json.load(handle)
        if retained["source_sha256"]!=pins():
            raise ValueError("Pinned proof inputs changed")
        result=evaluate(retained["witness"])
        if result!=retained:
            raise ValueError("Directed replay differs from the retained receipt")
    else:
        inputs,output=args.certify
        result=evaluate(json.loads(inputs.read_text()))
        with lzma.open(output,"wt",encoding="utf-8") as handle:
            json.dump(result,handle,indent=2)
            handle.write("\n")
    print({key:value for key,value in result.items()
           if key not in {"witness","bounds","source_sha256"}})


if __name__=="__main__":
    main()
