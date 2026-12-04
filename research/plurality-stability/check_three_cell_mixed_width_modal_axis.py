"""Directed one-axis modal bound for the mixed-width palette."""
from math import factorial
from pathlib import Path
import sys
import argparse

import numpy as np
from flint import arb, ctx, fmpq as Q

sys.path.insert(0,str(Path("research/plurality-stability").resolve()))
from check_three_cell_mixed_width_palette import cosine_moments, outer_row

AMPLITUDE=Q(12809,10000)
DECAY=Q(311,500)
CAP=Q(7,25)
VINFINITY=Q(-7723,10000)

def row_table(lo,hi):
    dlo,dhi=1-hi*hi,1-lo*lo
    moments=cosine_moments(130,row_difference=True)
    s,t=lo/dhi.sqrt(),hi/dlo.sqrt()
    coef=[max(q.lower(),arb(0))*s*arb(2).sqrt()**n
          *(arb(1)+arb(n)/2).gamma()/factorial(n)
          for n,q in enumerate(moments) if n]
    table=[]
    for i in range(800):
        left,right=s*arb(i)/200,t*arb(i+1)/200
        left_power,right_power=(-left*left/2).exp(),(-right*right/2).exp()
        bound=arb(0)
        for weight in coef:
            bound+=weight*min(left_power.lower(),right_power.lower())
            left_power*=left
            right_power*=right
        table.append(bound.lower())
    return table,outer_row(arb(4),lo,hi)


def checker(low,high):
    ctx.prec=100
    lo,hi=arb(low),arb(high)
    dlo,dhi=1-hi*hi,1-lo*lo
    table,tail_d=row_table(lo,hi)
    rcap=4
    panels=800
    mass,low_f,high_f,low_row=[],[],[],[]
    ep = hi*hi/(2*dlo)
    for i in range(panels):
        left,right = arb(i)/200,arb(i+1)/200
        mass.append(((-left*left/2).exp()-(-right*right/2).exp()).upper())
        low_f.append((AMPLITUDE*(-DECAY*right*right).exp()).lower())
        high_f.append((AMPLITUDE*(-DECAY*left*left).exp()).upper())
        lower = (left*table[i]).lower()
        low_row.append(lower)
        if i >= 60:
            assert 2*Q(3,100)*(AMPLITUDE-low_f[-1]) < CAP*lower, (i,lower)
    # First 0<=R<=.3 uses the explicit linear coefficient directly.
    radius=arb(3)/10
    linear=min(table[:60])
    assert 2*Q(3,100)*AMPLITUDE*DECAY*radius < CAP*linear

    tail_mass=(-arb(rcap*rcap)/2).exp().upper()
    assert 2*Q(3,100)*AMPLITUDE < CAP*tail_d
    mass.append(tail_mass)
    low_f.append(arb(0))
    high_f.append((AMPLITUDE*(-arb(DECAY)*rcap*rcap).exp()).upper())
    low_row.append(tail_d)
    # Median price bounds the numerator absolutely for all labels.
    lnf=arb(2).log()
    variation=AMPLITUDE/(1+2*DECAY)*(1-(-2*DECAY*lnf).exp())
    assert 2*variation < Q(7,10)

    w=np.array([float(i) for i in mass])
    a=np.array([float(i) for i in low_f])
    b=np.array([float(i) for i in high_f])
    r=np.array([float(i) for i in low_row])
    midf=(a+b)/2
    worst=arb(0)
    price_rows=[]
    for sign in (-1,1):
        panels_to_check=[(Q(j,100),Q(j+1,100),0) for j in range(3,70)]
        while panels_to_check:
            left,right,depth=panels_to_check.pop()
            mid=(left+right)/2
            # Propose one price, using the convex derivative in the middle.
            # None of the NumPy calculations is used in the verification.
            pmin,pmax=0.,float(AMPLITUDE)
            for _ in range(29):
                p=(pmin+pmax)/2
                t=float(mid)*sign*(midf-p)
                deriv=sign*(w[t < -float(CAP)*r].sum()-2*w[2*t>float(CAP)*r].sum())
                if deriv < 0:
                    pmin=p
                else:
                    pmax=p
            price=Q(round(2**20*(pmin+pmax)/2),2**20)

            fa,fb=(low_f,high_f) if sign>0 else (high_f,low_f)
            passed=True
            maxratio=arb(0)
            for edge in (left,right):
                total=arb(0)
                for mass_i, fa_i, fb_i, low_d in zip(mass,fa,fb,low_row,strict=True):
                    n=(-edge*sign*(fa_i-price)-CAP*low_d).upper()
                    p=(2*edge*sign*(fb_i-price)-CAP*low_d).upper()
                    total+=mass_i*max(arb(0),n,p)
                # Tangent to lambda^2 at the midpoint. The positive-part
                # integral with one price is convex in lambda.
                target=arb(2*mid*edge-mid*mid)
                passed = passed and bool(total<target)
                maxratio=max(maxratio,(total/target).upper())
            if passed:
                worst=max(worst,maxratio)
                price_rows.append([sign,str(left),str(right),int(price*2**20)])
            else:
                assert depth<8,(sign,left,right,price,maxratio)
                panels_to_check.extend([(left,mid,depth+1),(mid,right,depth+1)])
    print("Modal directional cap",CAP,"worst interval ratio",worst,"cases",len(price_rows))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--low",default="0.9")
    p.add_argument("--high",default="0.9")
    a=p.parse_args()
    checker(a.low,a.high)
