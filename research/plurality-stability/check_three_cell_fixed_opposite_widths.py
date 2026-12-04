"""Verify fixed opposite width profiles with shared radial switch costs."""

from fractions import Fraction as Q
from functools import lru_cache
from math import log1p
from statistics import median

from flint import arb, ctx

from check_three_cell_joint_radial_head import enclosed, envelope_integral

LO, HI = Q(8985,10000), Q(9028,10000)
A, B = Q(531,1000), Q(71,200)
HEAD = Q(81,1000)


@lru_cache(maxsize=None)
def support_upper(x, y):
    """Balanced support for the two Laguerre coordinates."""
    a, b = A*x, B*y
    polynomial = a+b, -a-2*b, b/2
    c0,c1,c2 = map(float,polynomial)
    grid = [-log1p(-(i+0.5)/256) for i in range(256)]
    price = Q(round(median(c0+t*(c1+t*c2) for t in grid)*2**26),2**26)
    c,d,e = polynomial
    upper = envelope_integral(((c-price,d,e),(Q(0),Q(0),Q(0)),(Q(0),Q(0),Q(0))))
    return (upper+enclosed(price/2)).upper()


def verify_head():
    slabs = 128
    limit = enclosed(HEAD/2).sqrt()
    maximum = arb(0)
    for endpoint in (0,1):
        for j in range(slabs):
            left,right = Q(-1)+Q(2*j,slabs),Q(-1)+Q(2*(j+1),slabs)
            mean = (left+right)/2
            center = (Q(1),mean) if endpoint==0 else (mean,Q(1))
            norm = enclosed(sum(q*q for q in center)).sqrt()
            for v in (left,right):
                q = (Q(1),v) if endpoint==0 else (v,Q(1))
                projection = enclosed(sum(a*b for a,b in zip(q,center,strict=True)))/norm
                assert projection > 0
                ratio = support_upper(*q)/projection
                assert ratio < limit
                maximum = max(maximum,ratio.upper())
    print("Balanced binary radial joint head <= ",(2*maximum**2).upper(),flush=True)


def angular_density_upper(c, low, high):
    q = max((low*c).upper(),(high*c).upper())
    d = 1-q*q
    return (1-low*low)*(1/d+q*(arb.pi()/2+q.asin())/(d*d.sqrt()))


def self_excess_upper(low, high):
    panels = 1200
    a = 2*arb.pi()/3
    result = arb(0)
    for j in range(panels):
        left,right = arb(j)/panels,arb(j+1)/panels
        minus = (a*(1-right)).cos()
        plus = max((a*(1+left)).cos().upper(),(a*(1+right)).cos().upper())
        weight = (right-left)*(1-(left+right)/2)
        result += weight*(angular_density_upper(minus,low,high)
                          +angular_density_upper(plus,low,high))/2
    return result.upper()


def verify_band():
    assert enclosed(LO)**2 > arb(2)/3
    assert enclosed(LO)**4 > arb(1)/3
    assert 2*(3/arb.pi()**2/arb(4))/(arb(2)/3)**2 > arb(17)/50
    margins = []
    for slab in range(12):
        low, high = map(enclosed, (LO+slab*(HI-LO)/12,LO+(slab+1)*(HI-LO)/12))
        scale = max(((low**2-low**6)/enclosed(A**2)).upper(),
                    ((low**4-low**6)/enclosed(B**2)).upper())
        floor = ((1-high**6)/2-enclosed(HEAD)*scale).lower()
        assert floor > 0
        angular = arb(0)
        previous = arb(0)
        for j in range(1,39):
            radius = arb(j)/100
            a = low*radius**2/(1-low**2)
            v = a*(-a**2/4).exp()/2
            available = floor-2*(1-(-radius**2/2).exp())
            assert available > 0 and v > previous and a < arb(2).sqrt()
            angular += available*(v-previous)
            previous = v
        margin = floor+arb(17)/50*angular-self_excess_upper(low,high)
        assert margin > 0,(slab,margin)
        margins.append(margin.lower())
    print("Uniform normalized fixed half-width perturbation margin",min(margins),flush=True)


if __name__=="__main__":
    ctx.prec = 100
    verify_head()
    verify_band()
