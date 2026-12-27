"""Directed bounds for QJA1–QJA4. Use python-flint and assertions."""
from flint import arb as A, ctx

assert __debug__
ctx.prec = 150
pi = A.pi()
phi0 = (2*pi).rsqrt()


def phi(x):
    return phi0*(-x*x/2).exp()


def fibers():
    d = A(".65")
    assert A("1.13") > A(3).sqrt()*d
    assert 4*A(".37")*phi(A("1.5")) > A(".15")
    assert phi(A("1.5"))*A("-.5").exp() > A(".075")
    moment = 2*d**3*phi(d)/3
    assert moment > A(".058")
    assert A(".025")*pi*d < A(".15")
    gain = moment*(A(".025")/9-2*A(".025")**2/A(".9"))
    assert gain > A(".00008")
    print("Euclidean coefficient exceeds", gain)


def gaussian():
    r = A(".9999")
    h = A(".01")
    p = A(".003")
    assert A(".75")*A(2).sqrt()/(2*pi) < A(".17")
    assert 1-h*h > r*r and p**3 < A(".031")**5
    assert A(".065")**5*p**2 < A(".01")**5
    assert 1/(2*pi*r) < A(".16") and 1/(1+r) < A(".501")
    assert (-A(".01")**2).exp()/(2*pi) > A(".15")
    assert 2*(2/(pi*r)).sqrt() < A("1.60") and 2/r < A("2.01")
    assert A(".325")*r.rsqrt() < A(".326")
    # Normalize lengths by p^(2/5). Use the largest linear coefficient
    # and largest denominator separately on each subinterval.
    worst = A(0)
    for i in range(13):
        lo, hi = A(i)/100, A(i+1)/100
        linear = A(".16")*A(".501")*(A("1.60")*(A(".065")-A(".45")*hi)
                                     +A("2.01")*hi)+A(".17")*A(".031")
        scale = A(".065")+A(".031")-A(".124")*lo
        cost = linear**2*scale**3/(4*A(".15")*A(".00008"))
        assert cost < A(".009")
        worst = worst.max(cost)
    print("Nested disks cost at most", worst)
    assert A(".031")/A(".13")+A(".05") < A(".30")
    assert (A(".5")-A(".30")*phi0)*2*phi(A(".30"))*r > A(".28")
    assert 2*phi0/(1+r) < A(".41")
    assert (-A(".01")**2).exp()/(2*pi) > A(".158")
    assert 2/(2*pi)**2 < A(".051")
    assert 2*A(".158")*A(".28")/(24*A(".05"))-A(".051") > A(".02")
    assert A(".16")*2*A(".41")+A(".17") < A(".305")
    assert A(".305")**2*h**3/(4*A(".02")) < A(".009")
    assert A(".0196")-A(".009") > A(".01")


fibers()
gaussian()
