"""Verify a conditional clipped-reference sector of the exact aligned-arc comparison."""

import argparse
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import math
import lzma
import json

import numpy as np
from flint import arb, arb_mat, arb_poly, ctx

import check_three_cell_full_row_tilts as base
import check_three_cell_full_row_two_modes as compare
from check_three_cell_flat_row_spectral import FlatRowQuadrature, EXTERIOR_FLOOR


RATE=Fraction(3,4)
CENTER=Fraction(154,1000)
SECTOR=(Fraction(3,2000),Fraction(3,500),Fraction(9,25))
PROFILE_PANELS=256
INTEGRATION_PANELS=16384
HEAD=44
CUT=8
ROW_CUT=10
DENOMINATOR=2**20
RECEIPT=Path(__file__).with_name("three_cell_clipped_reference_comparison_verification.json.xz")


def enclose(number):
    if isinstance(number,Fraction):
        return arb(number.numerator)/number.denominator
    return arb(number)


def normalized_trial(trial_witness=None):
    angular = base.cc10.proof.spent.sharp_moments(base.cubic.BAND.mode_order)
    r=enclose(RATE)
    d0,k,beta,_,row,modes,_ = base.cubic.mixed_parts(
        r,RATE,RATE,angular,base.cubic.ROWS,base.cc10.INITIAL_GAIN,Fraction(0))
    assert d0 == 1
    rule=FlatRowQuadrature(2048, ROW_CUT,2*base.cubic.BAND.mode_order)
    tt,uu,ww=rule.radial_moments(d0,k,beta,row)
    if trial_witness is None:
        gram=base.restricted.centered_gram(modes,tt,uu,ww)
        trial_witness=[a[0] for a in compare.propose_directions(gram)["directions"]]
    if len(trial_witness) != len(modes) or not all(type(w) is int for w in trial_witness):
        raise ValueError("Invalid trial direction")
    coeff=[f.sqrt()*w/compare.DENOMINATOR for f,w in zip(modes,trial_witness)]
    center=sum(c*u for c,u in zip(coeff,uu))/ww
    norm2=sum(coeff[i]*coeff[j]*tt[i+j] for i in range(len(coeff)) for j in range(len(coeff)))-center**2*ww
    assert norm2 >0
    return arb_poly(row),arb_poly(coeff),center,norm2.sqrt(),ww,trial_witness,tt


def polynomial_weight(row,k,y):
    return y*row(y)*(-k*y*y).exp()/4


def gamma_moment(power,rate,point):
    shape=arb(power+1)/2
    return (rate*point**2).gamma_upper(shape)/rate**shape


def hessian_cap(row, moments):
    """Enclose the absolute mixed derivative kernel in (C4)."""
    r=enclose(RATE)
    k=r**2
    d=1-k
    cutoff=arb(ROW_CUT)
    order=(len(moments)-1)//2
    coefficients=[d]
    for j in range(1,order+1):
        coefficients.append(coefficients[-1]*2*r/j)
    scales=[coefficient.sqrt() for coefficient in coefficients]
    gram=arb_mat(order+1,order+1)
    diagonal_cap=arb_mat(order+1,order+1)
    for i,first in enumerate(scales):
        diagonal_cap[i,i]=arb(7)
        for j in range(i+1):
            gram[i,j]=gram[j,i]=first*scales[j]*moments[i+j]
    pivot=compare.ldlt_margin(diagonal_cap-gram)

    panels=65536
    width=cutoff/panels
    trace=arb(0)
    for j in range(panels):
        lo=j*width
        y=lo.union(lo+width).nonnegative_part()
        integrand=8*d*((k-(1-r)**2)*y*y).exp()/row(y)
        trace+=integrand.upper()*width
    floor=enclose(EXTERIOR_FLOOR)
    trace+=d*(-(1-r)**2*cutoff**2).exp()/(floor*(1-r)**2)
    tail=(trace-sum(gram[j,j] for j in range(order+1))).upper()
    cap=enclose(Fraction(1753,250))
    if not pivot > 0 or not 0 <= tail < cap-7:
        raise ValueError("Inconclusive cap on the absolute mixed kernel")
    return cap,pivot,tail,trace.upper()


def evaluate(sector, retained=None):
    amplitude_delta, direction_radius, residual_ratio=sector
    ctx.prec=120
    r=enclose(RATE)
    k=r*r
    d=1-k
    row,mode,c,norm,ww,witness,moments=normalized_trial(None if retained is None else retained["trial"])
    cap,pivot,operator_tail,trace_bound=hessian_cap(row,moments)
    amp=enclose(CENTER)
    amp_radius=enclose(amplitude_delta)
    eta=enclose(residual_ratio)
    v=(1/arb(2).sqrt(),-1/arb(2).sqrt(),arb(0))
    vv=(-1/arb(6).sqrt(),-1/arb(6).sqrt(),2/arb(6).sqrt())
    sig=[amp*(arb(207)*10**5*v[i]-arb(857)*10**4*vv[i])/10**8 for i in range(3)]
    xi=[amp*(-arb(612)*10**4*v[i]+arb(258)*10**4*vv[i])/10**8 for i in range(3)]
    width=arb(CUT)/PROFILE_PANELS
    horizon=arb(CUT)
    floor=enclose(EXTERIOR_FLOOR)
    qlist=[]
    if retained is None:
        for j in range(PROFILE_PANELS):
            x=(arb(j)+arb(1)/2)*width
            W=polynomial_weight(row,k,x)
            raw=[float((arb(1)/3+((amp*v[i]+sig[i])*(mode(x)*(-k*x*x).exp()-c)/norm+xi[i])/W).mid())
                 for i in range(3)]
            u=np.sort(raw)[::-1]
            l=(np.cumsum(u)-1)/np.arange(1,4)
            idx=(u>l).sum()-1
            q=np.maximum(np.array(raw)-l[idx],0)
            rlist=[math.floor(DENOMINATOR*x) for x in q]
            slack=DENOMINATOR-sum(rlist)
            if slack<0:
                raise ValueError("Unexpected midpoint normalization")
            rlist[int(np.argmax(q))]+=slack
            qlist.append(rlist)
    else:
        qlist=retained["reference"]
    if len(qlist) != PROFILE_PANELS or not all(
        len(q) == 3 and all(type(x) is int for x in q) and min(q) >= 0
        and sum(q) == DENOMINATOR for q in qlist
    ):
        raise ValueError("Invalid simplex reference")
    refs=[[arb(x)/DENOMINATOR for x in q] for q in qlist]
    delta_a=(amp_radius+(amp+amp_radius)*enclose(direction_radius)).upper()
    hrad2=(amp+amp_radius)**2*eta**2+sum(i*i for i in sig)+sum(i*i for i in xi)*ww
    miss=arb(0)
    tailW=floor*(-d*ROW_CUT**2).exp()/d
    for i,coef in enumerate(row):
        shape=arb(i+3)/2
        tailW+=coef/4*((horizon**2).gamma_upper(shape)-(arb(ROW_CUT)**2).gamma_upper(shape))
    miss+=2*tailW
    support_width=arb(CUT)/INTEGRATION_PANELS
    assert INTEGRATION_PANELS%PROFILE_PANELS==0
    normals=[]
    if retained is not None and len(retained["normals"]) != INTEGRATION_PANELS:
        raise ValueError("Invalid list of support normals")
    for j in range(INTEGRATION_PANELS):
        start=j*support_width
        stop=(j+1)*support_width
        mid=start+support_width/2
        y=start.union(stop).nonnegative_part()
        Q=row(y)
        if not Q > 0:
            raise ValueError("The interior row denominator is not positive")
        exp_y=(-k*y*y).exp()
        W=y*Q*exp_y/4
        F=(mode(y)*exp_y-c)/norm
        iref=j//(INTEGRATION_PANELS//PROFILE_PANELS)
        if retained is None:
            w=polynomial_weight(row,k,mid)
            f=(mode(mid)*(-k*mid*mid).exp()-c)/norm
            raw=np.array([
                float((arb(1)/3+((amp*v[i]+sig[i])*f+xi[i])/w).mid())
                for i in range(3)
            ])
            sort=np.sort(raw)[::-1]
            lam=(np.cumsum(sort)-1)/np.arange(1,4)
            idx=(sort>lam).sum()-1
            g0=raw-np.maximum(raw-lam[idx],0)
            proposal=[round(z*DENOMINATOR) for z in g0]
        else:
            proposal=retained["normals"][j]
        if len(proposal) != 3 or not all(type(z) is int for z in proposal):
            raise ValueError("Invalid support normal")
        normals.append(proposal)
        g=[arb(z)/DENOMINATOR for z in proposal]
        mass=((-d*start*start).exp()-(-d*stop*stop).exp())/d
        dist2_lower= 2*sum((((amp*v[i]+sig[i])*F+xi[i])+W/3)*g[i] for i in range(3))
        dist2_lower-= W*(2*max(g)+sum(x*x for x in g))
        dist2_lower-= 2*sum(x*x for x in g).sqrt()*delta_a*abs(F).upper()
        hrad2-=max(arb(0),dist2_lower.lower())*mass
        square_error=arb(2)
        aa=[W/3+(amp*v[i]+sig[i])*F+xi[i]+(-delta_a).union(delta_a)*abs(F).upper() for i in range(3)]
        if W>0:
            projection_errors=[]
            for active in range(1,8):
                idx=[i for i in range(3) if active & 1<<i]
                center=(sum(aa[i] for i in idx)-W)/len(idx)
                dd=[a-center for a in aa]
                if any((dd[i]<0 if i in idx else dd[i]>0) for i in range(3)):
                    continue
                vals=[(dd[i]/W).nonnegative_part() if i in idx else arb(0) for i in range(3)]
                projection_errors.append(sum((vals[i]-refs[iref][i])**2 for i in range(3)).upper())
            if not projection_errors:
                raise ValueError("No compatible active simplex face")
            square_error=min(square_error,max(projection_errors))
        miss+= (W*square_error).upper()*mass
    hrad2=(hrad2.upper().nonnegative_part().sqrt()+miss.upper().sqrt())**2
    if not hrad2 > 0:
        raise ValueError("Nonpositive supported radius")
    # First integrate the exact retained polar head of the reference.
    angles=[[arb.pi()*p for p in q] for q in refs]
    sine=[[[ (m*p).sin()/(m*arb.pi()) if m else p/arb.pi() for p in q]
           for q in angles] for m in range(HEAD+1)]
    cosines=[[[ (m*p).cos() if m else arb(1) for p in q] for q in angles]
             for m in range(HEAD+1)]
    base_feat=[(m*arb.pi()/3).sin()/(m*arb.pi()) if m else arb(1)/3 for m in range(HEAD+1)]
    grads=[[[arb(0) for _ in range(HEAD+1)] for _ in range(3)] for _ in range(PROFILE_PANELS+1)]
    deficit=arb(0)
    for n in range(HEAD+1):
        ng=(1+arb(n)/2).gamma()
        at=[((j*width)**2).gamma_upper(1+arb(n)/2,1) for j in range(PROFILE_PANELS+1)]
        mweights=[a-b for a,b in zip(at,at[1:])]
        for m in range(n%2,n+1,2):
            c_nm= d*r**n*ng**2/(math.factorial((n-m)//2)*math.factorial((n+m)//2))
            if m:
                c_nm*=2
            ref=[sum(w*sine[m][j][i] for j,w in enumerate(mweights))+at[-1]*base_feat[m]
                 for i in range(3)]
            deficit+=c_nm*sum((z-base_feat[m])*(z+base_feat[m]) for z in ref)
            derivative=[2*c_nm*z/ng for z in ref]
            for j in range(PROFILE_PANELS):
                for i in range(3):
                    grads[j][i][n]+=derivative[i]*cosines[m][j][i]
            for i in range(3):
                grads[-1][i][n]+=derivative[i]*((m*arb.pi()/3).cos() if m else arb(1))
    omit=(1+r)*r**(HEAD+1)
    g_upper2=arb(0)
    for j in range(PROFILE_PANELS+1):
        mean=[sum(grads[j][i][n] for i in range(3))/3 for n in range(HEAD+1)]
        gg=[arb_poly([grads[j][i][n]-mean[n] for n in range(HEAD+1)]) for i in range(3)]
        if j<PROFILE_PANELS:
            lo=j*width
            dh=width/8
            steps=8
        else:
            lo=horizon
            dh=arb(ROW_CUT-CUT)/256
            steps=256
        for ns in range(steps):
            a=lo+ns*dh
            y=a.union(a+dh).nonnegative_part()
            # (dn/W) times exp(-2*k*y²) = 8 exp(-y²)/row(y).
            g_upper2+=(8*(-y*y).exp()*sum((g(y)**2).nonnegative_part() for g in gg)/row(y)).upper()*dh
        if j==PROFILE_PANELS:
            exterior=sum((g*g for g in gg),arb_poly([arb(0)]))
            g_upper2+=sum(cg*gamma_moment(n+1,1+k,arb(ROW_CUT))/floor
                          for n,cg in enumerate(exterior.coeffs()))
    grad=g_upper2.upper().sqrt()+2*(omit*cap).upper().sqrt()
    excess=(deficit+omit+grad*hrad2.upper().sqrt()+cap*hrad2.upper()).upper()
    if not excess < 0:
        raise ValueError(f"Inconclusive sector with upper excess {excess}")
    return dict(rate=str(RATE),amplitude_center=str(CENTER),delta_amplitude=str(amplitude_delta),
                direction_radius=str(direction_radius),residual_ratio=str(residual_ratio),
                normalized_trial="first dyadic Ritz direction in original polynomial/flat row",
                trial=witness,reference=qlist,normals=normals,head=HEAD,row_cut=ROW_CUT,reference_cut=CUT,
                projection_approximation_squared=str(miss.upper()),
                radius_squared=str(hrad2.upper()),hessian_cap="1753/250",
                hessian_finite_pivot=str(pivot),hessian_tail=str(operator_tail),
                hessian_trace=str(trace_bound),
                gradient=str(grad.upper()),objective=str(deficit.upper()),
                excess=str(excess),source_sha256=pins())

def pins():
    import check_three_cell_flat_row_spectral as flat

    path=Path(__file__)
    return flat.pins() | {
        path.name: sha256(path.read_bytes()).hexdigest(),
        Path(flat.__file__).name: sha256(Path(flat.__file__).read_bytes()).hexdigest(),
    }


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    action=parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--certify",type=Path,metavar="OUTPUT")
    action.add_argument("--verify",nargs="?",const=RECEIPT,type=Path,metavar="RECEIPT")
    args=parser.parse_args()
    if args.verify:
        with lzma.open(args.verify,"rt",encoding="utf-8") as handle:
            retained=json.load(handle)
        if retained["source_sha256"] != pins():
            raise ValueError("The pinned proof inputs changed")
        result=evaluate(SECTOR,retained)
        if result != retained:
            raise ValueError("Directed replay differs from the retained receipt")
    else:
        result=evaluate(SECTOR)
        with lzma.open(args.certify,"wt",encoding="utf-8") as handle:
            json.dump(result,handle,indent=2)
            handle.write("\n")
    print({key:value for key,value in result.items()
           if key not in {"trial","reference","normals","source_sha256"}})


if __name__=="__main__":
    main()
