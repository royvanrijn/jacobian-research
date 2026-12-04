"""Directed exclusion for an ordinary exterior chart of word 0102."""
from collections import Counter
from fractions import Fraction as Q
import sys
from flint import arb, ctx

ctx.prec = 100
PI = arb.pi()
ROOT2 = arb(2).sqrt()
ROOT2PI = (2 * PI).sqrt()
PRICE = arb(1) / 10

def exact(v):
    return arb(v.numerator) / v.denominator

def bracket(t):
    return exact(t[0]).union(exact(t[1]))

def F(x):
    return (1 + (x / ROOT2).erf()) / 2

def value_simplex(r):
    return arb(1) / 3 + 3 * ((-r).acos() ** 2 - (r / 2).acos() ** 2) / (4 * PI ** 2)

def energy_bound(a,b,c,r,prices):
    points = (a,b,c)
    quant = [F(x) for x in points]
    p=(quant[0]-quant[1]+quant[2],quant[1]-quant[0],1-quant[2])
    tail = r ** 9
    energy = tail + (1-tail)*sum(x**2 for x in p) - 2*sum(x*y for x,y in zip(p,prices))
    hermite_prev = [arb(0)]*3
    hermite = [arb(1)]*3
    density = [(-x*x/2).exp()/ROOT2PI for x in points]
    for n in range(1,9):
        x,y,z = [a*b/arb(n).sqrt() for a,b in zip(hermite,density)]
        energy += (r**n-tail)*((x-y+z)**2+(y-x)**2+z**2)
        hermite_prev,hermite = hermite,[(x*y-arb(n-1).sqrt()*z)/arb(n).sqrt() for x,y,z in zip(points,hermite,hermite_prev)]
    return energy

def exclusion(cell, margin):
    rr, aa, bb, cc = cell
    if aa[0]>=bb[1] or bb[0]>=cc[1]:
        return "order"
    a,b,c = map(bracket,(aa,bb,cc))
    r=bracket(rr); sigma=(1-r**2).sqrt()
    # Use exact factored expressions when the interface/source coordinates coincide.
    aa_self,b_self,c_self=[(1-r)*x/sigma for x in (a,b,c)]
    left=2*(F((b-r*a)/sigma)-F(aa_self))+1-F((c-r*a)/sigma)-1
    mid=2*(F(b_self)-F((a-r*b)/sigma))+1-F((c-r*b)/sigma)-1
    if not (left-mid).contains(0):
        return "equality"
    left=left.intersection(mid)
    right=2*(1-F(c_self))+F((b-r*c)/sigma)-F((a-r*c)/sigma)-1
    p0=-(left+right)/3
    p1=p0+left
    p2=p0+right
    prices=(p0,p1,p2)
    if any(v < -PRICE or v > PRICE for v in prices):
        return "price"
    # Both tied scores must be at least one third after prices are subtracted.
    if (F((b-r*a)/sigma)-F(aa_self)-p1 < arb(1)/3
        or F(b_self)-F((a-r*b)/sigma)-p1 < arb(1)/3
        or 1-F(c_self)-p2 < arb(1)/3):
        return "winner"
    # Centered prices lie in the signed bounds (PE2).
    prices=tuple(v.intersection((-PRICE).union(PRICE)) for v in prices)
    if energy_bound(a,b,c,r,prices)<value_simplex(exact(rr[0]))-margin:
        return "energy"
    return None

def price_and_compactness_check():
    a,b=Q("0.78"),Q("0.9")
    for j in range(24):
        l=exact(a+(b-a)*j/24); u=exact(a+(b-a)*(j+1)/24)
        s=value_simplex(l)
        assert s-1+u.acos()/PI+(1-u)/6 > -PRICE
        assert (1-s)/2-(1-u)/3 < PRICE
    # chi=(1-r)/sqrt(1-r^2) >= 2/9.
    assert 1/arb(19).sqrt()>arb(2)/9
    # U2(c)>=7/30 and U2(c)<=.6 gives -2<c<4.
    assert 1-F(arb(8)/9)<arb(7)/30
    assert F(arb(4)/9)>arb(3)/5
    # U1(b)>=7/30 gives b>-4; U0(a)<=.6 gives a<2.
    # For a<=-8 and b>-4, U0(a)<=Phi(chi*a)+Phi((ra-b)/sigma).
    assert F(-arb(16)/9)+F(-arb(112)/50 / (1-(arb(39)/50)**2).sqrt())<arb(7)/30
    assert 2 * (1 - F(1 / (1 - (arb(39) / 50) ** 2).sqrt())) < arb(7) / 30


def verify(lo,hi):
    levels=Counter()
    margin=arb(1)/100
    root=((lo,hi),(Q(-8),Q(2)),(Q(-4),Q(4)),(Q(-2),Q(4)))
    stack=[(root,0)]
    while stack:
        cell, depth=stack.pop()
        reason=exclusion(cell,margin)
        if reason is not None:
            levels[reason]+=1
            continue
        if depth>=60:
            raise ValueError(f"unresolved cell {cell}")
        # A given uncertainty in r moves the conditional means and sigma.
        axis=max(range(4),key=lambda j:(8 if j==0 else 1)*(cell[j][1]-cell[j][0]))
        a,b=cell[axis]
        mid=(a+b)/2
        for half in ((a,mid),(mid,b)):
            stack.append((cell[:axis]+(half,)+cell[axis+1:],depth+1))
    print("ordinary 0102 excluded",str(lo),str(hi), "gap > 1/100", dict(levels), flush=True)

if __name__=="__main__":
    price_and_compactness_check()
    lo,hi=tuple(map(Q,sys.argv[1:])) if len(sys.argv)>1 else (Q("0.78"),Q("0.9"))
    assert Q("0.78")<=lo<=hi<=Q("0.9")
    verify(lo,hi)
