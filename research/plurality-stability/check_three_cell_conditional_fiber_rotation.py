"""Directed signs for the balanced even-slice selective-resampling example."""

from fractions import Fraction
from functools import lru_cache

from flint import arb, ctx
from scipy.special import ndtri

RATE = Fraction(9, 10)
WORD = (2, 2, 2, 0, 0, 1, 1, 1, 1, 2, 0, 0)
SUBDIVISION = 200
DYADIC = 2**40


def q(value):
    return arb(value.numerator)/value.denominator


def normal_cdf(x):
    return ((x/arb(2).sqrt()).erf()+1)/2


@lru_cache(maxsize=None)
def absolute_quantile(p):
    """Enclose the absolute normal quantile by checking both dyadic ends."""
    if p == 0:
        return arb(0)
    if p == 1:
        return None
    target = (1+q(p))/2
    proposal = round(DYADIC*ndtri(float((1+p)/2)))
    left, right = arb(proposal-16)/DYADIC, arb(proposal+16)/DYADIC
    if not normal_cdf(left) < target < normal_cdf(right):
        raise ValueError(f"Unverified absolute quantile at {p}")
    return left.union(right)


def conditional_probability(x, left, right, rho, sigma):
    if right is None:
        return 1-normal_cdf((left-rho*x)/sigma)+normal_cdf((-left-rho*x)/sigma)
    return (normal_cdf((right-rho*x)/sigma)-normal_cdf((left-rho*x)/sigma)
            +normal_cdf((-left-rho*x)/sigma)-normal_cdf((-right-rho*x)/sigma))


def signed_density(x, y, rho, sigma):
    if x is None or y is None:
        return arb(0)
    d = sigma*sigma
    same = (-(x*x+y*y-2*rho*x*y)/(2*d)).exp()
    opposite = (-(x*x+y*y+2*rho*x*y)/(2*d)).exp()
    return (same-opposite)/(2*arb.pi()*sigma)


def main():
    ctx.prec = 100
    rho = q(RATE)
    sigma = (1-rho*rho).sqrt()
    n = len(WORD)
    if sorted(WORD) != [0]*4+[1]*4+[2]*4:
        raise ValueError("Unbalanced assignment word")
    g = [absolute_quantile(Fraction(k,3)) for k in range(4)]
    h = [absolute_quantile(Fraction(j,n)) for j in range(n+1)]
    value, slope = arb(0), arb(0)
    step = arb(1)/(n*SUBDIVISION)
    for j, i in enumerate(WORD):
        sl, sr, tl, tr = h[j], h[j+1], g[i], g[i+1]
        slope += 2*(signed_density(sr,tr,rho,sigma)-signed_density(sl,tr,rho,sigma)
                    -signed_density(sr,tl,rho,sigma)+signed_density(sl,tl,rho,sigma))
        for k in range(SUBDIVISION):
            left = absolute_quantile(Fraction(j*SUBDIVISION+k,n*SUBDIVISION))
            right = absolute_quantile(Fraction(j*SUBDIVISION+k+1,n*SUBDIVISION))
            if right is None:
                value += step*arb(0).union(arb(1))
            else:
                value += step*conditional_probability(left.union(right),tl,tr,rho,sigma)
    if not (value < arb(3)/10 and slope > arb(2)/5):
        raise ValueError(f"Unexpected value or slope {value}, {slope}")
    improvement = rho.acos()/arb.pi()*(arb(1)/3-value)
    if not improvement > arb(47)/10000:
        raise ValueError("Insufficient gain")
    print("Cross stability at 9/10",value)
    print("Cross-rate derivative at 9/10",slope)
    compact_gain = improvement.lower()-(-arb(8)).exp()
    if not compact_gain > arb(48)/10000:
        raise ValueError("Insufficient gain after radial truncation")
    print("Gain from an orthogonal auxiliary",improvement)
    print("Compact auxiliary gain lower bound",compact_gain.lower())


if __name__ == "__main__":
    main()
