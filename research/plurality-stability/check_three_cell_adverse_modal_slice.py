"""Replay an exact aligned-arc exclusion on a complete adverse modal slice."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

import numpy as np
from flint import arb, arb_poly, arb_mat, ctx

import check_three_cell_clipped_reference_comparison as cr
import check_three_cell_flat_row_spectral as flat
import check_three_cell_priced_modal_cover as priced
import check_three_cell_profile_sensitive_cover as profile

RATE=Fraction(39,50)
DY=Fraction(1,16)
LIMIT=16
STEPS=24
QDEN=128
PDEN=2**24
PANELS=1024
STRIDE=4
HEAD=96
CUT=8
DENOMINATOR=PDEN
MU=Fraction(999,500)
MODAL_RADIUS=Fraction(1,2000)
HEAD_OPERATOR_CAP=3
RECEIPT=Path(__file__).with_name("three_cell_adverse_modal_slice_verification.json.xz")

def signed_cap(reference,normalized,perron=None):
    rate,dy,steps,split=RATE,DY,STEPS,Fraction(1,2)
    ctx.prec=120
    r=cr.enclose(rate)
    d=1-r*r
    k=r*r
    h=cr.enclose(dy)
    count=int(Fraction(LIMIT)/dy)
    last=int(Fraction(8)/dy)
    assert count*dy==LIMIT and last*dy==8 and len(reference)%last==0
    assert flat.flat_row_lower(r*10)>arb(11)/25
    Q,mode,c,norm,*_=normalized
    mode=mode*(1/norm)
    c=c/norm
    xy=arb_poly([arb(0),arb(1)])
    fp=mode.derivative()-2*k*xy*mode
    fpp=fp.derivative()-2*k*xy*fp
    m1=[]
    variance=[]
    exact_mass=[]
    eps=arb(1)/50
    frac=cr.enclose(split)

    mass=[]
    weights=[]
    volume=[]
    coords=[]
    for i in range(count):
        a,b=i*h,(i+1)*h
        vol=((-d*a*a).exp()-(-d*b*b).exp())/d
        volume.append(vol)
        coords.append((a,b))
        outside=i*dy>=10
        assert outside or (i+1)*dy<=10
        def density(y,do_second):
            if outside:
                exp=(-d*y*y).exp()
                v=arb(50)/11
                if do_second:
                    return (v*y*exp, v*(1-2*d*y*y)*exp,
                            v*(4*d*d*y*y*y-6*d*y)*exp)
                return v*y*exp
            T=2*k-1
            base=8*(T*y*y).exp()/Q(y)
            if not do_second:
                return base
            log_first=2*T*y-Q.derivative()(y)/Q(y)
            log_second=2*T-Q.derivative().derivative()(y)/Q(y)+(Q.derivative()(y)/Q(y))*(Q.derivative()(y)/Q(y))
            return base,base*log_first,base*(log_first*log_first+log_second)
        integ=arb(0)
        first=arb(0)
        ref_max=arb(0)
        derivative_max=arb(0)
        step=h/32
        prev=density(a,False)
        Fprev=mode(a)*(-k*a*a).exp()-c
        for j in range(32):
            lo=a+j*step
            hi=lo+step
            y=lo.union(hi).nonnegative_part()
            SS=density(hi,False)
            Fhi=mode(hi)*(-k*hi*hi).exp()-c
            base,dbase,ddb=density(y,True)
            kexp=(-k*y*y).exp()
            ff=mode(y)*kexp-c
            df=fp(y)*kexp
            ddf=fpp(y)*kexp
            ef=(abs(ddb*ff+2*dbase*df+base*ddf).upper()*step*step/8).upper()
            ee=(abs(ddb).upper()*step*step/8).upper()
            integ+=((prev+SS)/2+(-ee).union(ee))*step
            first+=((prev*Fprev+SS*Fhi)/2+(-ef).union(ef))*step
            prev=SS
            Fprev=Fhi
            if not outside:
                ref_max=max(ref_max,cr.polynomial_weight(Q,k,y).upper())
            derivative_max=max(derivative_max,abs(df).upper())
        exact_mass.append(integ)
        mass.append(integ.upper())
        weights.append(arb(11)/25 if outside else ref_max)
        m1.append(first)
        variance.append((derivative_max*h/2)**2*integ.upper())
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
    witnesses=[]
    ppivots=[]
    final_caps=[]
    augmented_norms=[]
    tail=d*(25/11)*(-(1-r)**2*LIMIT**2).exp()/(1-r)**2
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
        S=[[arb(0)]*count for _ in range(count)]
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
                signed=arb(0)
                diag=arb(0)
                for u,v,weight in zip(cosplus[m+1],cosminus[diff+1],omega):
                    high=kernel(u,True)
                    low=(kernel(v,False)).lower()
                    high=high.upper()
                    gain=max(arb(0),low-high)
                    mixed+=d*weight*max(arb(0),high-low)
                    signed+=d*weight*(high+low)
                    diag+=d*weight*gain
                S[i][j]=S[j][i]=signed
                mij=(mixed*(mass[i]*mass[j]).sqrt()).upper()
                U[i][j]=U[j][i]=mij
                D[i]+=(diag*volume[j]/weights[i]).lower()
                if j!=i:
                    D[j]+=(diag*volume[i]/weights[j]).lower()
        if perron is None:
            matrix=np.array([[float(x) for x in row] for row in U])
            lowering=np.array([float(((1-frac)*x).lower()) for x in D])
            matrix+=np.diag(max(lowering)+1-lowering)
            guess=np.ones(count)
            for _ in range(3000):
                guess=matrix@guess
                guess/=np.max(guess)
            raw=[max(1,round(x*2**120)) for x in guess]
        else:
            raw=perron[label]
        if len(raw)!=count or not all(type(v) is int and v>0 for v in raw):
            raise ValueError("Invalid absolute-kernel test vector")
        witnesses.append(raw)
        cap=max((sum(v*t for v,t in zip(row,raw))/raw[i]-(1-frac)*D[i]).upper()
                for i,row in enumerate(U))
        wcap=arb(1)/5 if label==0 else arb(3)/10
        nz=[]; mz=[]; centered_variance=arb(0)
        for i in range(count):
            ww=wcap+frac*D[i]-eps
            if not ww>0:
                raise ValueError('Nonpositive signed row')
            nz.append((exact_mass[i]/ww).sqrt())
            mz.append(m1[i]/ww/nz[-1])
            centered_variance+=variance[i]/ww
        extw=wcap-tail-8*tail/eps
        assert extw>0
        # The exterior head probe is bounded analytically with separate positive prices.
        at=arb(LIMIT)**2
        ext0=(arb(25)/11)*(-d*at).exp()/d/extw
        deg=mode.degree()
        # The polynomial can be sign changing. Use coefficientwise majorant.
        add=sum(abs(a)*arb(LIMIT)**j for j,a in enumerate(mode))
        ext1p=((arb(25)/11)*add**2*at**(-deg)*
               ((1+k)*at).gamma_upper(1+deg)/(1+k)**(1+deg)/extw).upper()
        ext1=(2*ext1p+2*c*c*ext0).upper()
        # Probe defect D is bounded above by diag(2 ext0, Var_inner+2 ext1).
        d0=max((2*ext0).upper(),arb(1)/1000)
        d1=max((centered_variance+2*ext1).upper(),arb(1)/1000)
        n0=[x.mid() for x in nz]
        m0=[x.mid() for x in mz]
        rad=arb(0)
        A=arb_mat(count,count)
        for i in range(count):
            rsum=arb(0)
            for j in range(count):
                A[i,j]=S[i][j].mid()*n0[i]*n0[j]
                rsum+=abs(S[i][j]*nz[i]*nz[j]-A[i,j]).upper()
            rad=max(rad,rsum.upper())
        delta=arb(1)/20
        pen=((1-delta)/delta*(
            sum(abs(x-y).upper()**2 for x,y in zip(nz,n0))/d0+
            sum(abs(x-y).upper()**2 for x,y in zip(mz,m0))/d1)).upper()
        Z=arb_mat(count,count)
        for i in range(count):
            for j in range(i+1):
                I=1-rad-pen if i==j else arb(0)
                V=I-A[i,j]+(1-delta)*(n0[i]*n0[j]/d0+m0[i]*m0[j]/d1)
                Z[i,j]=Z[j,i]=V
        pivot=cr.compare.ldlt_margin(Z)
        ppivots.append(pivot)
        O=(cap+tail+((cap-tail)**2+32*tail).sqrt())/2
        final_caps.append((wcap+O).upper())
        signed_norm=max(sum(S[i][j]*(mass[i]*mass[j]).sqrt()
                            for j in range(count)).upper() for i in range(count))
        outer_price=max(eps,(tail+8*tail/eps).upper())
        augmented_norms.append((signed_norm+max(x.upper() for x in D)/2+O+cr.enclose(MU)
                                +outer_price+HEAD_OPERATOR_CAP).upper())

    total=max(final_caps)
    if not total<arb(133)/200:
        raise ValueError(f"Inconclusive signed upper Taylor cap {total}")
    return dict(cap=str(total),per_label=list(map(str,final_caps)),
                pivots=list(map(str,ppivots)),perron=witnesses,
                augmented_norm=str(max(augmented_norms)))


class AdverseQuadrature(priced.PolarQuadrature):
    def tangent_bound(self, data):
        widths=data["ref"]
        if len(widths)!=PANELS or not all(
            len(p)==3 and all(type(x) is int and x>=0 for x in p)
            and sum(p)==DENOMINATOR for p in widths
        ):
            raise ValueError("Invalid dyadic reference")
        if not all(len(data[key])==3 and all(type(x) is int for x in data[key])
                   and sum(data[key])==0 for key in ("pi","xi")):
            raise ValueError("Invalid label prices")
        pi=[arb(x)/DENOMINATOR for x in data["pi"]]
        xi=[arb(x)/DENOMINATOR for x in data["xi"]]
        shift=[self.c*pi[i]-xi[i] for i in range(3)]
        values=[[arb(x)/DENOMINATOR for x in p] for p in widths]
        centered=[[x-arb(1)/3 for x in p] for p in values]
        # Exact ordinary balance by one panel correction. Require that it
        # stays inside the dyadic width enclosure used by the Hessian.
        per=PANELS//128
        bands=[((-(self.d*(j*self.width)**2)).exp()
                -(-(self.d*((j+1)*self.width)**2)).exp())/self.d for j in range(PANELS)]
        adjustment=[sum(w*x[i] for w,x in zip(bands,centered)) for i in range(3)]
        for j in range(PANELS//8,PANELS//2):
            lo=j//per*per
            nearby=widths[lo:lo+per]
            proposed=[values[j][i]-adjustment[i]/bands[j] for i in range(3)]
            if all(arb(min(x[i] for x in nearby)*128//DENOMINATOR)/128 < proposed[i] <
                   arb(-((-max(x[i] for x in nearby)*128)//DENOMINATOR))/128
                   for i in range(3)):
                values[j]=proposed
                centered[j]=[p-arb(1)/3 for p in proposed]
                correction=j
                break
        else:
            raise ValueError("No compatible ordinary balance correction")
        qnorm_squared=sum(w*sum(x*x for x in p) for w,p in zip(self.weight,centered))
        angular=cr.base.cc10.proof.spent.sharp_moments(cr.base.cubic.BAND.mode_order)
        _,_,_,_,row,head,_=cr.base.cubic.mixed_parts(
            self.r,RATE,RATE,angular,cr.base.cubic.ROWS,cr.base.cc10.INITIAL_GAIN,Fraction(0))
        data=[]
        for j in range(PANELS+1):
            t=(j*self.width)**2
            ex=(-t).exp()
            gammas=[ex,t.gamma_upper(arb(3)/2)]
            for n in range(2,len(head)):
                gammas.append(arb(n)/2*gammas[n-2]+t**(arb(n)/2)*ex)
            data.append(gammas)
        radial=[[sum((data[j][n]-data[j+1][n])*centered[j][i] for j in range(PANELS))
                 for i in range(3)] for n in range(len(head))]
        Q=sum(c*sum(x*x for x in u) for c,u in zip(head,radial))
        mu=arb(999)/500
        qa=[sum(x*y[i] for x,y in zip(self.P.coeffs(),radial)) for i in range(3)]
        A=sum(x*x for x in qa).sqrt()
        hpoly=[arb_poly([2*c*v[i] for c,v in zip(head,radial)]) for i in range(3)]
        bound=mu*qnorm_squared-Q+sum(x*y for x,y in zip(pi,qa))
        pols=[[[arb(0) for _ in range(HEAD+1)] for _ in range(3)]
              for _ in range(PANELS+1)]
        for m in range(HEAD+1):
            phase=arb_mat(PANELS+1,3)
            cosines=[]
            for j in range(PANELS):
                if m:
                    res=[(arb.pi()*m*x).sin_cos() for x in values[j]]
                    for i,(si,_) in enumerate(res):
                        phase[j,i]=si/(arb.pi()*m)
                    cosines.append([co for _,co in res])
                else:
                    for i,x in enumerate(values[j]):
                        phase[j,i]=x
                    cosines.append([arb(1)]*3)
            for i in range(3):
                phase[PANELS,i]=self.baseline[m]
            cosines.append([(arb.pi()*m/3).cos()]*3)
            features=self.mass.transpose()*phase
            for n in range(m,HEAD+1,2):
                coefficient=self.pair_coeff[n,m]
                ref=[features[n,i] for i in range(3)]
                bound+=coefficient*sum((x-self.baseline[m])*(x+self.baseline[m])
                                       for x in ref)
                expansion=[2*coefficient*x/self.shape[n] for x in ref]
                for j in range(PANELS+1):
                    for i in range(3):
                        pols[j][i][n]+=expansion[i]*cosines[j][i]
        # Center the derivative at each radius. The reference leaves the tail at b.
        for j in range(PANELS+1):
            for n in range(HEAD+1):
                mean=sum(pols[j][i][n] for i in range(3))/3
                for i in range(3):
                    pols[j][i][n]-=mean
        for j in range(PANELS):
            bound-=sum(pols[j][i][n]*self.shape[n]*self.mass[j,n]*centered[j][i]
                       for i in range(3) for n in range(HEAD+1))

        h=self.width/STRIDE
        for j in range(PANELS):
            pp=[2*self.xx*(arb_poly(p)+h) for p,h in zip(pols[j],hpoly)]
            pp2=[priced.second_poly(p,arb(1)) for p in pp]
            q=[2*mu*x for x in centered[j]]
            st=j*STRIDE
            def eval_max(node):
                # The quadratic support is the value at a simplex projection.
                y,ex,_ed,mode,row,flat=node
                linear=[pp[i](y)*ex-pi[i]*mode-q[i]*row+shift[i]*flat for i in range(3)]
                penal=self.penalty*row
                if not penal > 0:
                    if y != 0:
                        raise ValueError("Nonpositive pointwise quadratic coefficient")
                    return max(a.upper() for a in linear)
                xx=[values[j][i]+linear[i]/(2*penal) for i in range(3)]
                branches=[]
                for mask in range(1,8):
                    active=[i for i in range(3) if (mask >> i)&1]
                    threshold=(sum(xx[i] for i in active)-1)/len(active)
                    dd=[x-threshold for x in xx]
                    if any((dd[i]<0 if i in active else dd[i]>0) for i in range(3)):
                        continue
                    pp0=[dd[i].nonnegative_part() if i in active else arb(0) for i in range(3)]
                    value=sum(a*(z-arb(1)/3)-penal*(z-q0)*(z-q0)
                              for a,z,q0 in zip(linear,pp0,values[j]))
                    branches.append(value.upper())
                if not branches:
                    raise ValueError("No compatible active simplex face")
                return max(branches)
            val=eval_max(self.nodes[st])
            for n in range(st,st+STRIDE):
                cur=eval_max(self.nodes[n+1])
                y,ex,ep,ew,ef=self.errors[n]
                error=max(((abs(pp2[i](y)*ex)+abs(pi[i])*ep+
                           (abs(q[i])+2*self.penalty)*ew+abs(shift[i])*ef)).upper() for i in range(3))
                bound+=h*((val+cur)/2+h*h*error/8)
                val=cur
        # The reference is constant on the exterior. Bound the centered score
        # and both price terms by absolute polynomial moments and a Gaussian tail.
        tail_g=sum(data[-1][n]*max(abs(hpoly[i][n]+(pols[-1][i][n] if n<=HEAD else arb(0))).upper()
                                   for i in range(3)) for n in range(len(head)))
        tail_mode=sum(abs(p)*(arb(CUT)**2).gamma_upper(1+arb(j)/2)
                       for j,p in enumerate(self.P))
        bound+=tail_g+tail_mode*max(abs(p).upper() for p in pi)+self.exterior*max(
            abs(s).upper() for s in shift)
        tail_W=sum(coef*((arb(8)**2).gamma_upper(arb(n+3)/2)-
                         (arb(10)**2).gamma_upper(arb(n+3)/2))/4
                     for n,coef in enumerate(row))
        tail_W+=arb(11)/25*(-self.d*100).exp()/self.d
        W_int=sum(self.weight)+tail_W
        tail_error=self.omit+self.error_gradient*(2*W_int).sqrt()
        total=(bound+tail_error).upper()
        if not total < -arb(1409)/10**6:
            raise ValueError(f"Inconclusive exact-arc tangent {total}")
        return dict(upper=str(total),amplitude=str(A),modal=list(map(str,qa)),
                    price_norm=str(sum(x*x for x in pi).sqrt().upper()),
                    correction=correction,tail=str(tail_error.upper()),qspec=str(Q))

def pins():
    paths=(Path(__file__),Path(profile.__file__),profile.RECEIPT)
    return profile.pins() | {p.name:sha256(p.read_bytes()).hexdigest() for p in paths}


def evaluate(witness):
    ctx.prec=120
    with patch.object(cr,"RATE",RATE):
        normalized=cr.normalized_trial(witness["trial"])
    row,*_,moments=normalized
    pivot,tail,trace=profile.absolute_cap(row,moments)
    signed=signed_cap(witness["reference"]["ref"],normalized,witness.get("perron"))
    gram,radial_tail=flat.finite_gram(RATE,RATE)
    size=gram.nrows()
    trial=arb_mat(size,1,[arb(x)/cr.compare.DENOMINATOR for x in witness["trial"]])
    compressed,_=cr.compare.compress(gram,trial)
    cap=arb_mat(size,size)
    for i in range(size):
        cap[i,i]=arb(HEAD_OPERATOR_CAP)
    full_pivot=cr.compare.ldlt_margin(cap-gram)
    for i in range(size):
        cap[i,i]=arb(6)/5
    complement=cr.compare.ldlt_margin(cap-compressed)
    if not 2-radial_tail > cr.enclose(MU):
        raise ValueError("The chosen adverse form omits too much positive tail")
    spectrum=dict(finite_complement_upper="6/5",tail_upper=str(radial_tail.upper()),
                  complement_pivot_lower=str(complement),
                  balanced_operator_pivot_lower=str(full_pivot))
    curvature=arb(signed["cap"])+cr.enclose(Fraction(6,5)-MU)
    if not curvature < -arb(13)/100:
        raise ValueError("The adverse objective lacks the required concavity")
    with patch.multiple(priced,RATE=RATE,PANELS=PANELS,STRIDE=STRIDE,HEAD=HEAD,
                        CUT=CUT,EPSILON=Fraction(1,10)), \
         patch.object(cr,"normalized_trial",lambda _:normalized), \
         patch.object(cr,"hessian_cap",lambda *_:(arb(8),pivot,tail,trace)):
        quad=AdverseQuadrature()
        check=quad.tangent_bound(witness["reference"])
    norm=arb(signed["augmented_norm"]).upper()
    c_head=(arb(1)/10+norm+norm**2/(arb(3)/100)).upper()
    radius=cr.enclose(MODAL_RADIUS)
    cell=(arb(check["upper"])+arb(check["price_norm"])*radius+c_head*radius**2).upper()
    if not cell < -arb(1)/2000:
        raise ValueError(f"Inconclusive modal neighborhood {cell}")
    return dict(
        rate=str(RATE),mu=str(MU),tangent=check,curvature=str(curvature.upper()),
        modal_radius=str(MODAL_RADIUS),cell_upper=str(cell),head_charge=str(c_head),
        signed={k:v for k,v in signed.items() if k!="perron"},
        spectral=spectrum,
        witness={**witness,"perron":signed["perron"]},source_sha256=pins(),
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
           if key not in {"witness","source_sha256"}})


if __name__=="__main__":
    main()
