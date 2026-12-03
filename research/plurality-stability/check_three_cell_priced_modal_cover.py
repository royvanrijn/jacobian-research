"""Directed priced tangents covering a modal annulus at rho=3/4."""
import argparse
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import lzma
import math
from flint import arb, arb_poly, arb_mat, ctx
import check_three_cell_clipped_reference_comparison as cr

ETA=Fraction(9,25)
A_MIN=Fraction(1,10)
A_MAX=Fraction(21,100)
MARGIN=Fraction(1,10**5)
HEAD=72
EPSILON=Fraction(1,2)
CUT=8
PANELS=512
STRIDE=4
DENOMINATOR=2**24
RECEIPT=Path(__file__).with_name("three_cell_priced_modal_cover_verification.json.xz")
RATE=Fraction(3,4)


def gaussian_second(exp_poly, x, rate):
    """Second derivative of exp(-rate*x*x)*poly(x) from its prebuilt polynomial."""
    return exp_poly(x)*(-rate*x*x).exp()


def derivative_poly(poly, rate):
    xx=arb_poly([arb(0),arb(1)])
    return poly.derivative()-2*rate*xx*poly


def second_poly(poly, rate):
    return derivative_poly(derivative_poly(poly,rate),rate)


class PolarQuadrature:
    def __init__(self):
        ctx.prec=120
        self.r=cr.enclose(RATE)
        self.k=self.r**2
        self.d=1-self.k
        self.eta=cr.enclose(ETA)
        self.amax=cr.enclose(A_MAX)
        with lzma.open(cr.RECEIPT,"rt") as f:
            self.trial=json.load(f)["trial"]
        row,P,c,norm,_ww,_trial,moments=cr.normalized_trial(self.trial)
        self.cap,self.pivot,self.ht,self.trace=cr.hessian_cap(row,moments)
        self.penalty=cr.enclose(EPSILON)
        self.lambda_value=self.cap+self.penalty
        self.c=c/norm
        self.P=P*(1/norm)
        self.width=arb(CUT)/PANELS
        self.xx=arb_poly([arb(0),arb(1)])
        self.mode_poly=2*self.xx*self.P
        self.row=self.xx*self.xx*row*(arb(1)/2)
        self.mode_poly2=second_poly(self.mode_poly,arb(1))
        self.row2=second_poly(self.row,arb(1))
        self.flat_poly=2*self.xx
        self.flat_poly2=second_poly(self.flat_poly,self.d)
        self.weight=[]
        gam_tail=[[((j*self.width)**2).gamma_upper(1+arb(n)/2)
                   for n in range(HEAD+1)] for j in range(PANELS+1)]
        row_tail=self.weight_tail(0)
        for j in range(PANELS):
            next_tail=self.weight_tail(j+1)
            self.weight.append(row_tail-next_tail)
            row_tail=next_tail
        self.gam_tail=gam_tail[-1]
        self.shape=[(1+arb(n)/2).gamma() for n in range(HEAD+1)]
        self.mass=arb_mat(PANELS+1,HEAD+1)
        for j in range(PANELS):
            for n in range(HEAD+1):
                self.mass[j,n]=(gam_tail[j][n]-gam_tail[j+1][n])/self.shape[n]
        for n in range(HEAD+1):
            self.mass[PANELS,n]=self.gam_tail[n]/self.shape[n]
        self.baseline=[(m*arb.pi()/3).sin()/(m*arb.pi()) if m else arb(1)/3
                       for m in range(HEAD+1)]
        self.pair_coeff=arb_mat(HEAD+1,HEAD+1)
        for n in range(HEAD+1):
            for m in range(n%2,n+1,2):
                self.pair_coeff[n,m]=self.d*self.r**n*self.shape[n]**2*(
                    2 if m else 1)/(math.factorial((n-m)//2)*math.factorial((n+m)//2))
        h=self.width/STRIDE
        self.nodes=[]
        for j in range(PANELS*STRIDE+1):
            y=j*h
            self.nodes.append((y,(-y*y).exp(),(-self.d*y*y).exp(),
                               self.mode_poly(y)*(-y*y).exp(),
                               self.row(y)*(-y*y).exp(),
                               self.flat_poly(y)*(-self.d*y*y).exp()))
        self.errors=[]
        for j in range(PANELS*STRIDE):
            p=self.nodes[j][0].union(self.nodes[j+1][0]).nonnegative_part()
            self.errors.append((
                p,(-p*p).exp(),
                abs(gaussian_second(self.mode_poly2,p,arb(1))).upper(),
                abs(gaussian_second(self.row2,p,arb(1))).upper(),
                abs(gaussian_second(self.flat_poly2,p,self.d)).upper(),
            ))
        self.exterior=(-self.d*CUT**2).exp()/self.d
        self.omit=(1+self.r)*self.r**(HEAD+1)
        self.error_gradient=2*(self.omit*self.cap).upper().sqrt()

    def weight_tail(self,j):
        at=(j*self.width)**2
        return sum(coefficient*at.gamma_upper(arb(n+1)/2)/2
                   for n,coefficient in enumerate(self.row.coeffs()))

    def priced_bound(self, data):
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
        qnorm_squared=sum(w*sum(x*x for x in p) for w,p in zip(self.weight,centered))
        # The terms outside the support are +lambda*||q-b||^2 - G_N(q-b).
        bound=self.lambda_value*qnorm_squared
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
            pp=[2*self.xx*arb_poly(p) for p in pols[j]]
            pp2=[second_poly(p,arb(1)) for p in pp]
            q=[2*self.lambda_value*x for x in centered[j]]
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
        tail_g=sum(g*max(abs(pols[-1][i][n]).upper() for i in range(3))
                   for n,g in enumerate(self.gam_tail))
        tail_mode=sum(abs(p)*(arb(CUT)**2).gamma_upper(1+arb(j)/2)
                       for j,p in enumerate(self.P))
        bound+=tail_g+tail_mode*max(abs(p).upper() for p in pi)+self.exterior*max(
            abs(s).upper() for s in shift)
        tail_error=self.omit+self.error_gradient*(self.amax*(1+self.eta**2).sqrt()+qnorm_squared.sqrt())
        return (bound+tail_error).upper(),pi


def verify_boxes(bounds,cap):
    start=cr.enclose(A_MIN)
    end=cr.enclose(A_MAX)
    scale=cap*(1+cr.enclose(ETA)**2)
    goal=-cr.enclose(MARGIN)
    projected=[]
    for c,pi in bounds:
        horizontal=(2*pi[0]-pi[1]-pi[2])/arb(6).sqrt()
        vertical=(-pi[1]+pi[2])/arb(2).sqrt()
        projected.append((c,horizontal,vertical))
    max_leaf=None
    covered=0
    queue=[(start,end,arb(0),arb(1),0)]
    while queue:
        al,au,tl,tu,depth=queue.pop()
        if depth>20:
            raise ValueError(("Not covered",*[float(x) for x in (al,au,tl,tu)]))
        t=tl.union(tu)*arb.pi()/3
        si,co=t.sin_cos()
        sl,cl=(tl*arb.pi()/3).sin_cos()
        su,cu=(tu*arb.pi()/3).sin_cos()
        def angular_bound(x,y):
            direct=(x*co+y*si).upper()
            if direct <= 0:
                return max((x*cl+y*sl).upper(),(x*cu+y*su).upper())
            return direct
        upper=min(max((c+scale*a*a+a*angular_bound(b,d)).upper() for a in (al,au))
                  for c,b,d in projected)
        if upper<goal:
            max_leaf=upper if max_leaf is None else max(max_leaf,upper)
            covered+=1
            continue
        if au-al> (end-start)*(tu-tl):
            mid=(al+au)/2
            queue.extend([(al,mid,tl,tu,depth+1),(mid,au,tl,tu,depth+1)])
        else:
            mid=(tl+tu)/2
            queue.extend([(al,au,tl,mid,depth+1),(al,au,mid,tu,depth+1)])
    return max_leaf,covered


def pins():
    path=Path(__file__)
    return cr.pins() | {
        path.name: sha256(path.read_bytes()).hexdigest(),
        cr.RECEIPT.name: sha256(cr.RECEIPT.read_bytes()).hexdigest(),
    }


def evaluate(seeds):
    calc=PolarQuadrature()
    bounds=[calc.priced_bound(seed) for seed in seeds]
    margin,leaves=verify_boxes(bounds,calc.lambda_value)
    return dict(
        amplitudes=list(map(str,(A_MIN,A_MAX))),
        eta=str(ETA),rate=str(RATE),head=HEAD,panels=PANELS,
        seeds=seeds,bounds=[str(c) for c,_ in bounds],
        margin=str(margin),leaves=leaves,
        hessian_cap=str(calc.cap),hessian_pivot=str(calc.pivot),
        hessian_tail=str(calc.ht),source_sha256=pins(),
    )


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    action=parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--certify",nargs=2,type=Path,metavar=("SEEDS","OUTPUT"))
    action.add_argument("--verify",nargs="?",const=RECEIPT,type=Path,metavar="RECEIPT")
    args=parser.parse_args()
    if args.verify:
        with lzma.open(args.verify,"rt",encoding="utf-8") as handle:
            retained=json.load(handle)
        if retained["source_sha256"]!=pins():
            raise ValueError("Pinned proof inputs changed")
        result=evaluate(retained["seeds"])
        if result!=retained:
            raise ValueError("The directed replay differs from the retained receipt")
    else:
        inputs,output=args.certify
        seeds=json.loads(inputs.read_text())
        result=evaluate(seeds)
        with lzma.open(output,"wt",encoding="utf-8") as handle:
            json.dump(result,handle,indent=2)
            handle.write("\n")
    print({key:value for key,value in result.items()
           if key not in {"seeds","bounds","source_sha256"}})


if __name__=="__main__":
    main()
