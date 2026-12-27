"""Directed scalar checks for RDC1–RDC4. Use python-flint and assertions."""
from flint import arb as A, ctx

assert __debug__
ctx.prec = 150
pi = A.pi()
r = A(".9335")
assert (1/A(2).sqrt()).erf()/2 > A(".34")
assert A(".34")*r*3/pi > A(".30")
assert (1-r*r).sqrt()*A(".75") < A(".27")
assert 2*((A(9)/64).sqrt()+A(".01")*A(".75").sqrt())**2 < A(".30")
# Signed nested truncations.
r = A(".9999")
x = A(".07")/A(".75")
assert x*x < A(".01") and 1-A(".01")**2 > r*r
assert (1+r+r*r)/(1+r) < A("1.51")
assert A(".325")*r.rsqrt() < A(".326")
assert A("-.5").exp()*r.rsqrt()/(1+r) < A(".31")
assert r**3*(-A(".007")**2).exp() > A(".999")
coef = A(".999")*A(".00008")-(A("1.51")*x+A(".31")*A(".07"))*(
    A(".07")+A(".326")*x)**3/pi
assert coef > A(".00002")
# Matched-weight floor and exterior transfer.
L = A(".00004")
assert (L/A(".07"))**2 < A("1e-6")
assert 2*A("1e-12")/(1+r)**2 < A("1e-9") and L**2/(1+r) < A("1e-9")
assert A(".325")*(2/(1+r)).sqrt() < A(".326")
assert A(".35")*A(".00008") > A(".00002")
assert 4*(A(".007")**2/4).exp() < A("4.1")
assert A("4.1") + 2*A(".00002") < 2*pi
print("PASS RDC1–RDC4. Signed truncation coefficient exceeds", coef)
