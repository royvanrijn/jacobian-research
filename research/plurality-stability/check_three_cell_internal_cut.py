"""Directed checks for ILC1--ILC8. The partition arguments are analytic."""

from fractions import Fraction
from flint import arb, ctx


def verify():
    if not __debug__:
        raise RuntimeError("Run without -O")
    ctx.prec = 160
    one = arb(1)
    pi = arb.pi()
    r0 = arb(".899")

    def tail(x):
        return (one-(x/arb(2).sqrt()).erf())/2

    # ILC2 at the half-cell split and ILC3 at the correlation endpoints.
    assert 2*(Fraction(1, 3)-Fraction(1, 6))/3 == Fraction(1, 9)
    assert (1-Fraction(17, 18))/3 == Fraction(1, 54)
    a, b = arb(".431"), arb(".968")
    assert tail(a) < one/3 and tail(b) < one/6
    assert 0 < a < b < 1
    for x in (0, 1):
        H = (-a*a/(1+x)).exp()+17*one/18*(-b*b/(1+x)).exp()+pi/9*(one-x*x).sqrt()
        assert H > arb("1.502")
        print(f"H({x}) >=", H.lower())

    # ILC4. Bound the positive midpoint coefficient on [.899,1].
    assert (-25*one/2).exp() < (1-r0)*(5*one/6)/540
    assert 3/(2*r0*r0*(1+r0)**2) < arb(".52")
    assert arb(".52") < 4*(1+2*r0)/8
    assert 8*(-25*(1+2*r0)/8).exp() < one/540
    assert Fraction(1, 54)-Fraction(1, 540) == Fraction(1, 60)
    # ILC6, ILC7.
    assert one/54-(-9*one/2).exp() > one/150
    assert one/3-arb(".184") > arb(".149") > tail(arb("1.1"))
    assert 2+162*(arb("1.1")**2/(1+r0)).exp() < 350
    assert one/350-arb("1e-8") > one/400
    assert (-a*a).exp() > 3*one/4
    print("ILC1--ILC8 scalar checks passed")


if __name__ == "__main__":
    verify()
