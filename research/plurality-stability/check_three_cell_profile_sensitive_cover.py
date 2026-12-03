"""Directed profiles and priced tangents covering a frozen modal band at .78."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb, arb_mat, ctx

import check_three_cell_clipped_reference_comparison as cr
import check_three_cell_priced_modal_cover as priced
from check_three_cell_flat_row_spectral import flat_row_lower

RATE=Fraction(39,50)
DY=Fraction(1,16)
LIMIT=12
STEPS=24
QDEN=128
PDEN=2**24
REFERENCE_CAP=Fraction(43,10)
A_MIN=Fraction(23,200)
A_MAX=Fraction(29,200)
ETA=Fraction(2,5)
MARGIN=Fraction(384,10**7)
BAND=(Fraction(77999,10**5),Fraction(78001,10**5))
ABSOLUTE_CAP=8
RECEIPT=Path(__file__).with_name("three_cell_profile_sensitive_cover_verification.json.xz")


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
                mixed=d*kernel(r,True)/2
                diag=arb(0)
                for u,v,weight in zip(cosplus[m+1],cosminus[diff+1],omega):
                    high=kernel(u,True)
                    mixed+=d*weight*high
                    diag+=d*weight*max(arb(0),(kernel(v,False)-high).lower())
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


def absolute_cap(row,moments):
    r=cr.enclose(RATE)
    d=1-r*r
    k=r*r
    order=(len(moments)-1)//2
    coeffs=[d]
    for j in range(1,order+1):
        coeffs.append(coeffs[-1]*2*r/j)
    scales=[x.sqrt() for x in coeffs]
    G=arb_mat(order+1,order+1)
    diagonal=arb_mat(order+1,order+1)
    for i,first in enumerate(scales):
        diagonal[i,i]=arb(7)
        for j in range(i+1):
            G[i,j]=G[j,i]=first*scales[j]*moments[i+j]
    pivot=cr.compare.ldlt_margin(diagonal-G)
    panel_count=65536
    width=arb(10)/panel_count
    trace=arb(0)
    for j in range(panel_count):
        start=j*width
        y=start.union(start+width).nonnegative_part()
        integrand=8*d*((k-(1-r)**2)*y*y).exp()/row(y)
        trace+=width*integrand.upper()
    trace+=d*(arb(25)/11)*(-(1-r)**2*100).exp()/(1-r)**2
    tail=(trace-sum(G[i,i] for i in range(order+1))).upper()
    if not pivot>0 or not 0<=tail<ABSOLUTE_CAP-7:
        raise ValueError("The absolute kernel is not controlled")
    return pivot,tail,trace.upper()


def overlap_witness(quad,seed):
    """Check that the band covers a balanced profile passing the radial head test."""
    panel=128
    count=len(seed["ref"])
    den=arb(PDEN)
    values=[[arb(v)/den-arb(1)/3 for v in m] for m in seed["ref"]]
    angular=cr.base.cc10.proof.spent.sharp_moments(cr.base.cubic.BAND.mode_order)
    _,_,_,_,_,features,_=cr.base.cubic.mixed_parts(
        quad.r,RATE,RATE,angular,cr.base.cubic.ROWS,
        cr.base.cc10.INITIAL_GAIN,Fraction(0))
    mode=quad.P.coeffs()
    moments=[]
    volumes=[]
    for j in range(count+1):
        a=j*quad.width
        x=a*a
        ex=(-x).exp()
        gammas=[ex,x.gamma_upper(arb(3)/2)]
        for n in range(2,len(mode)):
            gammas.append(arb(n)/2*gammas[n-2]+x**(arb(n)/2)*ex)
        moments.append(gammas)
        volumes.append((-quad.d*x).exp()/quad.d)
    masses=[volumes[j]-volumes[j+1] for j in range(count)]
    correction=[sum(m*z[i] for m,z in zip(masses,values)) for i in range(3)]
    values[panel]=[values[panel][i]-correction[i]/masses[panel] for i in range(3)]
    if not all(-arb(1)/3<z<arb(2)/3 for z in values[panel]):
        raise ValueError("The exact balance correction exits the simplex")
    norm2=sum(w*sum(z*z for z in p) for w,p in zip(quad.weight,values))
    modal=[]
    for j,p in enumerate(values):
        f=sum(m*(a-b) for m,a,b in zip(mode,moments[j],moments[j+1]))
        modal.append(f-quad.c*masses[j])
    a=[sum(v*z[i] for v,z in zip(modal,values)) for i in range(3)]
    amplitude=sum(x*x for x in a).sqrt()
    eta=(norm2/amplitude**2-1).sqrt()
    score=arb(0)
    for n in range(64):
        v=[sum((moments[j][n]-moments[j+1][n])*z[i] for j,z in enumerate(values))
           for i in range(3)]
        score+=features[n]*sum(x*x for x in v)
    surplus=score-2*norm2
    if not (cr.enclose(A_MIN)<amplitude<cr.enclose(A_MAX)
            and eta<cr.enclose(ETA) and surplus>arb(77)/10**4):
        raise ValueError("The overlap witness failed its directed tests")
    return dict(amplitude=str(amplitude),eta=str(eta),head_surplus=str(surplus),
                balance_correction_panel=panel)


def pins():
    paths=(Path(__file__),Path(priced.__file__),cr.RECEIPT)
    return cr.pins() | {p.name:sha256(p.read_bytes()).hexdigest() for p in paths}


def evaluate(witness):
    ctx.prec=120
    with patch.object(cr,"RATE",RATE):
        normalized=cr.normalized_trial(witness["trial"])
    row,*_,moments=normalized
    pivot,tail,trace=absolute_cap(row,moments)
    caps=[]
    with patch.multiple(priced,A_MIN=A_MIN,A_MAX=A_MAX,
                        ETA=ETA,RATE=RATE,MARGIN=MARGIN), \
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
        overlap=overlap_witness(quad,witness["references"][0]["seed"])
    if not BAND[1] <= Fraction(4,5):
        raise ValueError("Correlation band exceeds the derivative range")
    gap=-margin-cr.enclose(Fraction(10,3)*max(RATE-BAND[0],BAND[1]-RATE))
    if not gap > arb(5)/10**6:
        raise ValueError("Inconclusive margin throughout the correlation band")
    return dict(
        rate=str(RATE),band=list(map(str,BAND)),
        amplitudes=list(map(str,(A_MIN,A_MAX))),eta=str(ETA),
        witness=witness,source_sha256=pins(),
        caps=caps,absolute_tail=str(tail),absolute_pivot=str(pivot),
        bounds=[str(c) for c,_ in bounds],margin=str(margin),
        band_gap=str(gap.lower()),leaves=leaves,overlap=overlap,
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
