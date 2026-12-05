"""Directed middle-annulus winner and centroid checks for a balanced fixture."""
from fractions import Fraction as Q
from flint import arb, ctx
from check_three_cell_radial_angular_prices import enclose

def probability_lower(interval,t,a):
    d=1-interval*interval
    lam=interval*interval*t/d
    cutoff=a/d
    Pois=(-lam).exp()
    tail=(-cutoff).exp()
    gamma=tail
    result=Pois*(1-gamma)
    for k in range(1,34):
        Pois*=lam/k
        tail*=cutoff/k
        gamma+=tail
        result+=Pois*(1-gamma)
    return result.lower()

def verify():
    ctx.prec=120
    a=enclose(Q(75,53)).log()
    b=enclose(Q(3,2)).log()
    c=enclose(Q(75,47)).log()
    J=arb.pi()
    y=( (2*a).sqrt()+(2*b).sqrt())/(50*J)
    x=(-arb(1)/2).exp()/J
    assert a>enclose(Q(57,200)) and c<arb(1)/2
    assert min(2*x*x,3*y*y/2)>enclose(Q(18,100000))
    left,right=Q(9,10),Q(97,100)
    N=1400
    worst=arb(1)
    for n in range(N):
        lo=enclose(left+(right-left)*n/N)
        hi=enclose(left+(right-left)*(n+1)/N)
        r=lo.lower().union(hi.upper())
        worst=min(worst,probability_lower(r,enclose(Q(57,200)),a))
    assert worst>enclose(Q(5167,10000)),worst
    print("Centroid min eigenvalue >",float(min(2*x*x,3*y*y/2).lower()))
    print("Local winning label probability >",float(worst.lower()),"uniform .9 to .97")

if __name__=="__main__":
    verify()
