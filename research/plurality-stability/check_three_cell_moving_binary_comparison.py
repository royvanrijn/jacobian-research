"""Directed scalar checks for SW2, SW4 and SW6--SW15. Optional numerical SW3 test."""

import argparse

from flint import arb, ctx


def verify():
    if not __debug__:
        raise RuntimeError("Run without -O")
    ctx.prec = 160
    a = arb
    one = a(1)
    pi = a.pi()
    phi0 = 1/(2*pi).sqrt()
    r = a(".899")
    h = (1-r*r).sqrt()

    # Swept threshold surplus on |p| <= 1/2.
    assert phi0 * a("-.125").exp() > a(".35")
    assert (1-(one/8).sqrt().erf())/2 > a(".3")
    assert 2*a(".3")*a(".35")**2/4 > a(".018")
    # Anchor box and centroid gap.
    assert 2*phi0 * (-one/8-a(2).sqrt()/2).exp()/6 > a(".05")
    assert (-((a(4)+a(".8")**2).sqrt()+one/2)**2/2).exp()/(2*pi) > a(".004")
    assert a(".8")*5 - a(".8")**2/2 > a(".14")*25
    assert (a("1.5")-one/10)*(a("2.625")-one/10) > a("1.875")**2
    assert a(".004")*a(".14")/10 > a(".00005599")
    assert 120000*a(".004")*a("1.5")*a(".8")**2/4 > a("1.5")
    assert 120000*a(".00005599")*3/4 > a("1.5")
    assert phi0 < a(".4")
    assert 4+a("6.4")/a(".00005599") < 120000
    assert a(".05")/120000 > a("4e-7")

    # Conditional window density and time integral.
    assert 2*h < 1 and a("1.8")**2 > 3
    assert (-(one/2+h)**2/(2*(1-4*h*h))).exp()/(2*pi) > a(".02")
    assert a(".02")*(-one/8).exp()/8 > a(".002")
    time = (1/a("1.8")**2-one/4)/2
    assert time > a(".025")
    assert 2*a("4e-7")*a(".002")*time > a("4e-11")

    # Mixed pairs and the spectator.
    assert -a(".3")+2*a(3).sqrt()/5 < a(".4")
    assert a(".6")*r/2 > one/4
    assert one.exp() < 3
    assert 6*(6*pi).sqrt()/pi**2 < a("2.7")
    assert h/(2*(1+r)) < a(".12")
    # Maximum of x^2/3 - (r x - .12)^2/2 for x >= .12/r.
    assert (a(".12")**2/(3*r**2-2)).exp() < a("1.5")
    assert (one/3).exp() < a("1.5")
    assert 2*phi0*a("1.5")/pi < a(".4")
    prod = a(".8")*(3*pi).sqrt().sqrt()*a("1.5").sqrt()*h*h.sqrt()/(1+r)
    assert prod < a(".3")
    assert prod**2/(4*a(".012")) < a("1.875")
    assert a("2.7")+a(".4")+a("1.875") < 6
    tail = 6*(-a(225)/8).exp()
    assert tail < a("1e-11")
    assert 3*a(3)*a(3).sqrt()*pi.sqrt()/(4*60**2) < one/500
    assert a(".027")-a(".012")-a(6)/500 > 0
    # Recoloring and pricing in one frame.
    assert h*a(".1")/(1+r) < a(".025")
    assert 8*r-a(".025") > a("7.16")
    assert (6*(a("7.16")-1)-18).exp() > 10**8
    half = (one/2).atan()/(2*pi)
    for mass, cap in ((half, ".101"), (2*half, ".184")):
        assert mass+(mass*(1-mass)*(a(".01").exp()-1)).sqrt() < a(cap)

    def cdf(t):
        return (one+(a(t)/a(2).sqrt()).erf())/2

    assert cdf(".1") < a(".54")
    assert 4*phi0*a(".054")/(1+r) < a(".046")
    assert cdf("-.054")-a(".202") > cdf("-.60")
    assert 4*(a(".60")**2/2).exp()/(1+r) < a("2.54")
    assert a("1.5")*(a(".046")+a("1.27")*a(".202")) < a(".454")
    assert cdf("-1") < a(".184")
    assert (-one/(1+r)).exp()/(2*pi*a(".184")) > a(".51")
    assert a("1.25").sqrt()*h < a(".49")
    assert 1+a(".49")**2 > 2*one/3
    for t in (a(8), a(15)):
        expnt = -t*t/3+((a(".49")*t+a(".1"))**2+(t-8+a(".525"))**2)/2
        assert 180*pi*(2*pi).sqrt()*expnt.exp() < a(".003")
    reserve = one-a("1e-6")-a(".003")-a(".454")/a(".51")
    assert reserve > a(".10")
    assert a(".014") > a(6)/500
    print("SW2, SW4, SW6--SW15 scalar checks passed")
    print("Recoloring reserve coefficient at least", reserve.lower())
    print("Mixed product coefficient at most", prod.upper())
    print("Exterior charge coefficient at most", tail.upper())


def pilot():
    """Numerical quadrature on a shifted graph and its two continued binary graphs."""
    import numpy as np
    from numpy.polynomial.legendre import leggauss
    from scipy.optimize import brentq
    from scipy.special import ndtr, ndtri

    phi = lambda y: np.exp(-y*y/2)/np.sqrt(2*np.pi)
    # At height y>0 use thresholds x=a, x=p0, x=b0 for actual,
    # translated reference and continued binary line at height -y.
    x, w = leggauss(176)
    y = (x+1)*5
    w = 5*w
    base = y/np.sqrt(3)
    v, weight = leggauss(64)
    unit = (v+1)/2
    weight = weight/2
    for r in (.899, .95, .99):
        h = np.sqrt(1-r*r)
        angle = np.arccos(r)
        same = (w*phi(y))[:, None]*w*phi((y-r*y[:, None])/h)/h
        cross = (w*phi(y))[:, None]*w*phi((y+r*y[:, None])/h)/h

        def joint(a, b):
            # Integrate the Gaussian joint CDF derivative in the correlation angle.
            cdf = ndtr(a)[:, None]*ndtr(b)
            ss = a[:, None]**2+b*b
            product = a[:, None]*b
            for q, wt in zip(unit, weight):
                u = q*np.arcsin(r)
                cdf += wt*np.arcsin(r)/(2*np.pi)*np.exp(
                    -(ss-2*np.sin(u)*product)/(2*np.cos(u)**2))
            return cdf

        def half(d):
            return angle/np.pi*(weight@np.exp(-d*d/(1+np.cos(angle*unit))))

        def three(a, aa):
            marg = ndtr(a)[:, None]+ndtr(a)
            return 2*np.sum(same*(marg-2*aa)+cross*(marg-aa))

        def binary(a, b, aa, ab, bb):
            pa, pb = ndtr(a), ndtr(b)
            return np.sum(same*(pa[:, None]+pa+pb[:, None]+pb-2*(aa+bb))
                          + 2*cross*(pa[:, None]+pb-2*ab))

        ref = three(base, joint(base, base))
        for p in (-.35, .1, .4):
            slope = brentq(lambda k: (w*phi(y))@ndtr(p+k*y)-1/3, 0, 3, xtol=1e-14)
            a, p0, b0 = p+slope*y, p+base, p-base
            lm = -p*np.sqrt(3)/2
            swept = lm*(weight@(phi(unit*lm)*ndtr(-unit*p/2)))
            mass = (w*phi(y))@(ndtr(a)+ndtr(b0))
            assert abs(mass-ndtr(-lm)-swept) < 1e-10
            d = -ndtri(mass)
            aa, pp, bb = joint(a, a), joint(p0, p0), joint(b0, b0)
            ab, ap, pb = joint(a, b0), joint(a, p0), joint(p0, b0)
            cost = three(a, aa)-ref
            reserve = three(p0, pp)-ref+2*(half(d)-half(lm))
            both = 2*(binary(a, b0, aa, ab, bb)-half(d))
            linear = 4*np.sum(cross*(2*(ab-pb)-ap+pp))
            mixed = -2*np.sum(cross*(aa-2*ap+pp))
            err = cost-reserve-both-linear-mixed
            assert abs(err) < 1e-9 and reserve > .027*h*p*p
            print(f"pilot r={r} apex={p} Q/(h p^2)={reserve/(h*p*p):.6f} SW3 error={err:.3g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true", help="also run floating point SW3 quadrature")
    args = parser.parse_args()
    verify()
    if args.pilot:
        pilot()
