"""Directed scalar inequalities for the single-observation reversal."""

from flint import arb, ctx


def normal_cdf(x):
    return (1+(x/arb(2).sqrt()).erf())/2


def main():
    ctx.prec = 100
    pi = arb.pi()
    assert normal_cdf(-arb(11)/25) < arb(1)/3
    assert normal_cdf(arb(2)/5) < arb(2)/3
    center_gap = (-(arb(11)/25)**2).exp()/(2*pi)-3/(8*pi)
    assert center_gap > arb(1)/100
    assert (-arb(1)/8).exp()/(2*pi).sqrt() > arb(1)/3
    assert (3/pi).sqrt() > arb(9)/10
    assert arb(9)/(8*pi.sqrt()) < arb(3)/4
    assert 2/arb(2*pi*arb(1).exp()).sqrt() < arb(1)/2
    assert arb(1)/2+2/pi.sqrt() < 2
    d = arb(3)/1000
    slab_upper = 2*(-arb(2)/(25*d)).exp()
    simplex_lower = (arb(9)/500)*d/(4*500**2)
    assert slab_upper < simplex_lower
    lower_q, upper_q = -arb(431)/1000, -arb(43)/100
    assert normal_cdf(lower_q) < arb(1)/3 < normal_cdf(upper_q)
    q = lower_q.union(upper_q)
    density = (-(q*q)/2).exp()/(2*pi).sqrt()
    a = -q*(3/(8*pi))/density
    c = arb(3).sqrt()/(4*pi)
    assert c < a < 2*c
    assert 4*c*(a-2*c)*(arb(33)/2)+2*a*(c-a)*(arb(63)/8) < 0
    assert (arb(25)/4)*(-arb(17)/25).exp() < 4
    print("Centered deficit per cell", center_gap.lower())
    print("Slab upper and simplex lower at t=.997", slab_upper.upper(), simplex_lower.lower())


if __name__ == "__main__":
    main()
