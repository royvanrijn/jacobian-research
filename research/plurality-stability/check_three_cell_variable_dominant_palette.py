from math import comb, factorial
import argparse

import numpy as np
from scipy.optimize import minimize_scalar
from flint import arb, ctx, fmpq as Q

from check_three_cell_dominant_width_palette import check_operator, row_table

def angular_cosine_coefficients(segments, count):
    pi=arb.pi()
    coeff=[arb(0)]
    assert sum(a*(v-u)+b*(v*v-u*u)/2 for u,v,a,b in segments)==0
    for j in range(1,count+1):
        w=j*pi
        def primitive(x,a,b):
            return (a+b*x)*(w*x).sin()/w+b*(w*x).cos()/(w*w)
        coeff.append(sum(primitive(v,a,b)-primitive(u,a,b) for u,v,a,b in segments))
    moments=[sum(comb(n,k)*coeff[abs(n-2*k)] for k in range(n+1))/2**n
             for n in range(1,count+1)]
    return moments

def maximum_term(a,b,n):
    t=n-1
    def eval_at(x):
        return x**t*(-x*x/2).exp()
    result=max(eval_at(a).upper(),eval_at(b).upper())
    if n>1 and not (b*b<t or a*a>t):
        result=max(result,(arb(t)**(Q(t,2))*(-arb(t)/2).exp()).upper())
    return result

def upper_row(segments, rate, count=250):
    s=rate/(1-rate*rate).sqrt()
    npoints=400
    shape=[arb(2).sqrt()**n*(1+arb(n)/2).gamma()/factorial(n) for n in range(1,count+3)]
    coef=angular_cosine_coefficients(segments,count)
    # Positivity of every moment follows from the folded-density argument.
    assert coef[0]>0
    terms=[s*shape[n-1]*max(arb(0),gamma.upper()) for n,gamma in enumerate(coef,1)]
    xmax=s*4
    ratio=(xmax*xmax/(count+2)).upper()
    assert ratio < arb(1)
    # |cosine-power moment|<=2. The two parity branches are geometric;
    # after exp(-eta^2/2) is discarded their max is attained at eta=xmax.
    end_tail=2*s*(shape[count]*xmax**count+shape[count+1]*xmax**(count+1))/(1-ratio)
    rows=[]
    for j in range(npoints):
        a,b=s*j/100,s*(j+1)/100
        upper=sum(terms[n-1]*maximum_term(a,b,n) for n in range(1,count+1))
        rows.append((upper+end_tail).upper())
    return rows

def check_scalars():
    ctx.prec=120
    lo,hi=arb(".88"),arb(".9")
    D,Dt=row_table(lo,400,Q(1,100))
    P=((Q(0),Q(2,5),Q(3,2),Q(-15,2)),
       (Q(2,5),Q(4,5),Q(-2),Q(15,4)),
       (Q(4,5),Q(1),Q(-1,2),Q(0)))
    V=((Q(0),Q(2,5),Q(2),Q(-10)),
       (Q(2,5),Q(2,3),Q(16,3),Q(-10)),
       (Q(2,3),Q(4,5),Q(-29,3),Q(25,2)),
       (Q(4,5),Q(1),Q(1,3),Q(0)))
    pi=arb.pi()
    ku=angular_cosine_coefficients(P,2)
    du=angular_cosine_coefficients(V,2)
    assert ku[0]>0 and du[1]>0
    rows_k=upper_row(P,hi)
    rows_d=upper_row(V,lo)
    assert max(((arb(2)/3)*x/t).upper() for x,t in zip(rows_k,D,strict=True))<Q(21,5)
    assert max(((arb(1)/2)*x/t).upper() for x,t in zip(rows_d,D,strict=True))<Q(21,5)
    assert Dt>Q(5,21)
    d=1-hi*hi;beta=hi/d;gamma=(1-hi)/(2*(1+hi))
    schur=(2*pi/beta).sqrt()/d
    u0=(1/(2*gamma)).sqrt()
    u1=(3/(2*gamma)).sqrt()
    tail0=u0*(-gamma*u0*u0).exp()/Dt
    tail1=u1**3*(-gamma*u1*u1).exp()/Dt
    core0=max(((-gamma*(arb(j)/100)**2).exp()/v).upper() for j,v in enumerate(D))
    core1=max(((arb(j+1)/100)**2*(-gamma*(arb(j)/100)**2).exp()/v).upper() for j,v in enumerate(D))
    assert schur*max(core0,tail0)<80, schur*max(core0,tail0)
    assert schur*beta*max(core1,tail1)<14000, schur*beta*max(core1,tail1)
    def rank_upper(c):
        k=hi*hi/d+arb(1)/2-c*beta
        return 6/d*((pi/k).sqrt()/2+1/(2*k))
    assert rank_upper(0)<18
    assert rank_upper(Q(31,100))<23
    # Compute fixed first-derivative and Taylor remainders using exact rationals.
    assert Q(2,5)/Q(157,400)<Q(103,100)
    assert 3*Q(2,5)/Q(157,400)**2 < Q(8)
    assert 18*Q(2,5)/Q(157,400)**3 < Q(125)
    assert Q(103,100)*5*pi<17
    assert Q(250)/pi<80
    assert 17*arb(14000).sqrt()+128*arb(80).sqrt()<3200
    H=Q(5,2)*80+Q(17,4)*18+Q(5,2)*23
    assert H<19**2
    # |(A^2 D)''|<=210 min(1,a) in the angular kernel, with A=(2/5)/(1-3m).
    assert (Q(2,5)/Q(157,400))**2 < Q(26,25)
    assert 6*Q(2,5)**2/Q(157,400)**3 <16
    assert 54*Q(2,5)**2/Q(157,400)**4 <365
    assert Q(26,25)*36+32*2+365*Q(3,10)<211
    assert (pi/3).cos().lower()<=Q(1,2) and arb(1).exp()<3
    assert hi/d.sqrt()<(arb(21)/10)
    assert (hi/d.sqrt())*(pi/2).sqrt()<Q(27,10)
    for j,v in enumerate(D):
        l,u=Q(j,100),Q(j+1,100)
        rate=Q(9,2)*u+Q(27,10)
        if l:
            rate=min(rate,1/l)
        assert 211*rate/v <4400, (j,211*rate/v)
    assert 211/Dt<4400
    eps=Q(1,400)
    base=Q(4,5)+Q(11,25)*Q(8,25)
    lin_norm=Q(6,5)+19*eps
    err=Q(3200,2)*eps*eps
    assert arb(Q(3,2)*base).sqrt()<Q(6,5)
    upper=(base+Q(42,5)*eps+Q(2,3)*H*eps**2
           +Q(2,3)*(2*lin_norm*err+err*err)+2200*eps**2)
    assert upper <= 1-Q(1,160), upper
    print("first-order cross norm cap 4.2, nonlinear total coefficient",upper)

def check_modal():
    ctx.prec=120
    lo=arb(".88")
    table,tail=row_table(lo,400,Q(1,100))
    cap=Q(6,25)
    amin,amax=Q(157,160),Q(163,160)
    loads,lower,upper,rows=[],[],[],[]
    for j,dd in enumerate(table):
        l,u=arb(j)/100,arb(j+1)/100
        loads.append(((-l*l/2).exp()-(-u*u/2).exp()).upper())
        lower.append((-u*u/2).exp().lower())
        upper.append((-l*l/2).exp().upper())
        rows.append((l*dd).lower())
    for i in range(30,len(rows)):
        assert (arb(1)-lower[i])/50 < cap*amin*rows[i]
    assert arb(3)/10/100 < cap*amin*min(table[:30])
    assert arb(1)/50<cap*amin*tail
    loads.append(arb(-8).exp().upper())
    lower.append(arb(0));upper.append(arb(-8).exp().upper());rows.append(tail)
    x=np.array([float(i) for i in loads]); mid=np.array([float((l+u)/2) for l,u in zip(lower,upper,strict=True)])
    delta=np.array([float(cap*d) for d in rows])
    def proposal(lam,sign):
        def objective(price):
            t=lam*sign*(mid-price)
            aa=np.clip(np.divide(t,delta,out=np.zeros_like(t),where=delta>0),float(amin),float(amax))
            bb=np.clip(np.divide(-t,2*delta,out=np.zeros_like(t),where=delta>0),float(amin),float(amax))
            return x@np.maximum(0,np.maximum(2*t*aa-delta*aa*aa,-t*bb-delta*bb*bb))
        v=minimize_scalar(objective,bounds=(0,1),method="bounded")
        return Q(round(2**22*v.x),2**22)
    def parabola(l,d):
        if not d>0:
            return max(arb(0),l*amax)
        if l <= 2*d*amin:
            return l*amin-d*amin*amin
        if l >= 2*d*amax:
            return l*amax-d*amax*amax
        return l*l/(4*d)
    worst=arb(0)
    for sign in (-1,1):
        stack=[(Q(j,100),Q(j+1,100),0) for j in range(1,51)]
        while stack:
            a,b,n=stack.pop()
            m=(a+b)/2
            price=proposal(float(m),sign)
            ok=True
            out=arb(0)
            for lam in (a,b):
                vals=[]
                for l,u,d in zip(lower,upper,rows,strict=True):
                    lp=(2*lam*sign*((u if sign>0 else l)-price)).upper()
                    ln=(-lam*sign*((l if sign>0 else u)-price)).upper()
                    vals.append(max(arb(0),parabola(lp,cap*d).upper(),parabola(ln,cap*d).upper()))
                value=sum(z*v for z,v in zip(loads,vals,strict=True))
                target=2*m*lam-m*m
                if not value<target:
                    ok=False
                out=max(out,(value/target).upper())
            if ok:
                worst=max(worst,out)
            else:
                assert n<10
                stack.extend([(a,m,n+1),(m,b,n+1)])
    assert Q(51,100)>=amax/2
    print("variable-amplitude modal cap",cap,"worst ratio",worst)

if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--operator",action="store_true")
    args=parser.parse_args()
    if args.operator:
        check_operator(".88",".90")
    check_scalars()
    check_modal()
