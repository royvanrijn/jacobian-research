
"""Cached directed exclusion for ordinary stationary chart word 01020."""
from collections import Counter
from functools import lru_cache
import sys
from check_three_cell_repeated_exterior_0102 import (
    Q, arb, PRICE, ROOT2PI, exact, bracket, F, value_simplex,
    price_and_compactness_check,
)

THIRD=arb(1)/3
MARGIN=arb(1)/100
SQR=[arb(n).sqrt() for n in range(9)]

@lru_cache(maxsize=16384)
def rate(cell):
    r=bracket(cell)
    tail=r**9
    return r,(1-r**2).sqrt(),tail,

@lru_cache(maxsize=16384)
def energy_weights(cell):
    r,_,tail=rate(cell)
    return (tail, [r**n-tail for n in range(9)], value_simplex(exact(cell[0]))-MARGIN)

@lru_cache(maxsize=32768)
def cond(cell, obs, src):
    r,sigma,_=rate(cell)
    a,b=bracket(obs),bracket(src)
    return F((b-r*a)/sigma)

@lru_cache(maxsize=8192)
def diagonal(cell, wall):
    r,sigma,_=rate(cell)
    return F((1-r)*bracket(wall)/sigma)

@lru_cache(maxsize=8192)
def moments(cell):
    x=bracket(cell)
    phi=(-x*x/2).exp()/ROOT2PI
    p,h=arb(0),arb(1)
    out=[F(x)]
    for n in range(1,9):
        out.append(h*phi/SQR[n])
        p,h=h,(x*h-SQR[n-1]*p)/SQR[n]
    return out

def energy_pass(cell, prices):
    rr,*points=cell
    tails,weights,target=energy_weights(rr)
    A,B,C,D=map(moments,points)
    p1,p2=B[0]-A[0],D[0]-C[0]
    p0=1-p1-p2
    energy=tails+weights[0]*(p0**2+p1**2+p2**2)-2*(p0*prices[0]+p1*prices[1]+p2*prices[2])
    if not energy<target:
        return False
    for n in range(1,9):
        u,v=B[n]-A[n],D[n]-C[n]
        energy+=weights[n]*((u+v)**2+u**2+v**2)
        if not energy<target:
            return False
    return True

def exclusion(cell):
    rr, aa, bb, cc, dd=cell
    quarter=Q(1,4)
    if (aa[0]+quarter>=bb[1] or bb[0]>=cc[1] or cc[0]+quarter>=dd[1]
        or aa[0]+bb[0]>=0 or cc[1]+dd[1]<=0):
        return "order"
    own_a=cond(rr,aa,bb)-diagonal(rr,aa)
    own_b=diagonal(rr,bb)-cond(rr,bb,aa)
    left=2*own_a+cond(rr,aa,dd)-cond(rr,aa,cc)-1
    mid=2*own_b+cond(rr,bb,dd)-cond(rr,bb,cc)-1
    if not (left-mid).contains(0):
        return "equality"
    own_c=cond(rr,cc,dd)-diagonal(rr,cc)
    own_d=diagonal(rr,dd)-cond(rr,dd,cc)
    right=2*own_c+cond(rr,cc,bb)-cond(rr,cc,aa)-1
    last=2*own_d+cond(rr,dd,bb)-cond(rr,dd,aa)-1
    if not (right-last).contains(0):
        return "equality"
    left=left.intersection(mid)
    right=right.intersection(last)
    p0=-(left+right)/3
    p1=p0+left
    p2=p0+right
    prices=(p0,p1,p2)
    if any(v < -PRICE or v > PRICE for v in prices):
        return "price"
    if any(x<THIRD for x in (own_a-p1,own_b-p1,own_c-p2,own_d-p2)):
        return "winner"
    # Bound H_i=2U_i+U_other by the centered own interval maximum
    # and monotonicity of the spectator across the assigned interval.
    _,sigma,_=rate(rr)
    a,b,c,d=map(bracket,(aa,bb,cc,dd))
    h1=2*(2*F((b-a)/(2*sigma))-1)+cond(rr,bb,dd)-cond(rr,bb,cc)
    h2=2*(2*F((d-c)/(2*sigma))-1)+cond(rr,cc,bb)-cond(rr,cc,aa)
    m1=moments(bb)[0]-moments(aa)[0];m2=moments(dd)[0]-moments(cc)[0]
    bound=-THIRD+(left+1)*(2*THIRD-2*m1)+m1*h1+(right+1)*(2*THIRD-2*m2)+m2*h2
    if bound<energy_weights(rr)[2]:
        return "adjusted_scores"
    prices=tuple(v.intersection((-PRICE).union(PRICE)) for v in prices)
    if energy_pass(cell,prices):
        return "energy"
    return None

def verify(lo,hi):
    levels=Counter()
    root=((lo,hi),(Q(-8),Q(4)),(Q(-4),Q(4)),(Q(-4),Q(4)),(Q(-4),Q(8)))
    stack=[(root,0)]
    while stack:
        cell, depth=stack.pop()
        reason=exclusion(cell)
        if reason is not None:
            levels[reason]+=1
            continue
        if depth>=80:
            raise ValueError(f"unresolved cell {cell}")
        axis=max(range(5),key=lambda j:(8 if j==0 else 1)*(cell[j][1]-cell[j][0]))
        a,b=cell[axis]
        mid=(a+b)/2
        for half in ((a,mid),(mid,b)):
            stack.append((cell[:axis]+(half,)+cell[axis+1:],depth+1))
    print("ordinary 01020 excluded",str(lo),str(hi), "gap > 1/100", dict(levels), flush=True)

if __name__=="__main__":
    price_and_compactness_check()
    assert arb(7)/30*(1-(arb(9)/10)**2).sqrt()*ROOT2PI > arb(1)/4
    if len(sys.argv)>1:
        lo, hi = tuple(map(Q,sys.argv[1:]))
        if not Q(39,50)<=lo<=hi<=Q(9,10):
            raise ValueError("The rate band lies outside the checked wall and price bounds")
        verify(lo,hi)
    else:
        for index in range(39,45):
            verify(Q(index,50),Q(index+1,50))
