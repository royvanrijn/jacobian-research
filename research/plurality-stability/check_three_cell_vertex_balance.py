
#!/usr/bin/env python3
"""Directed constants for an arbitrary compact Gaussian simplex defect."""
from fractions import Fraction
from flint import arb, ctx

ctx.prec = 128

def cdf(x):
    return (1 + (x / arb(2).sqrt()).erf())/2


def lower_gap(lam, lo, hi):
    lam2 = lam**2
    regret = arb.pi()*(cdf(2*lo*lam)-arb(".5")) / (4*arb(3).sqrt()*lam2)
    positive_degrees = 2*(-lo**2*lam2).exp()*((hi*lam2).exp()-1)
    mass_zero_cost = (1-(-hi**2*lam2/2).exp())**2/2
    return regret - positive_degrees - mass_zero_cost


def check():
    for lam, target in [(arb(11)/20,arb(".01")),(arb(1)/2,arb(".15"))]:
        margins=[]
        for k in range(9000,10000):
            lo,hi=arb(k)/10000,arb(k+1)/10000
            gap=lower_gap(lam,lo,hi)
            assert gap>target
            margins.append(gap.lower())
        print("radius multiplier",lam,"minimum directed margin",min(margins))
    # Coefficient in the nonzero-mass bound after expanding the square.
    assert arb(2).sqrt()*(1-(-arb(1)/8).exp())<arb(".17")
    assert Fraction(".15")-Fraction(".17")/4-Fraction(1,16)==Fraction(".045")
    assert arb(".17")**2/(4*arb(".05"))<arb(".145")
    assert Fraction(4, 3 * 10**7) + Fraction(4, 9) < Fraction(1, 2)


if __name__=="__main__":
    check()
