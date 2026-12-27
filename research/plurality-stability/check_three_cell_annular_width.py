"""Directed scalar checks for AWC1–AWC4. Run with python-flint and assertions."""
from flint import arb as A, ctx

assert __debug__
ctx.prec = 150
pi = A.pi()
r, h = A(".9335"), A(".36")
q = A(".1")
assert 1-r*r < h*h
m0 = 1-A(-2).exp()
m1 = (pi/2).sqrt()*A(2).sqrt().erf()-2*A(-2).exp()
inner = r*(m1-2*q)-2*q*(q*q).exp()
assert inner > A(".47")
b = A(".9")
assert r*(1-pi**2/108)*m1/m0 > b
outer = m0-(-2*b).exp()*(1+2/b+1/b**2)
assert outer > A(".127")
assert 4*(q*(-2-2*(b-2*q)).exp()).sqrt() < A(".24")
assert 4*q.sqrt()*(2*q).exp() < A("1.6")
assert 2*A(4).exp() < 110

# Hilbert-Schmidt cost of the annulus against all exterior radii.
# Integral over x >= 2 of x exp(-x^2/2+t*x).
s = (pi/2).sqrt()
def panel(y):
    t = 2*y-b
    return (2*t-2).exp()+t*(t*t/2).exp()*s*((2-t)/A(2).sqrt()).erfc()

n = 256
bound = A(0)
for i in range(n):
    lo, hi = 2*A(i)/n, 2*A(i+1)/n
    bound += ((-lo*lo/2).exp()-(-hi*hi/2).exp())*panel(hi)
assert bound < 49
assert A(".47")-A(".30")-A(".10") > A(".06")
assert A(".127")-A(".24")**2/A("1.2")-A(".07") > A(".008")
assert 110+A("1.6")**2/A(".4")+28**2/A(".28") < 3000
print("AWC2 inner", inner, "outer", outer, "cross integral below", bound)

# Physical R >= 16, comparability min >= .65 max.
X = 16/h
t = A(".65")
a = r*t*X**2
assert a > 1100 and (t*r).sqrt() > A(".77")
assert A(".31")*8/3 < 17*(A(".32")**2/2)
assert 1-(pi*A(".08")).cos() > A(".03")
assert (A(2)/3)*a*(-A(".03")*a).exp()/A(".39") < A(1)/900
assert A(".27") < r-t and A(".27") < 1/t-1
assert 2*X*(-(A(".27")*X)**2/2).exp() < A(".001")/900

# The drift estimate conditions on the transverse standard normal.
assert (A("2.5")/A(2).sqrt()).erf() > A(".98")
# Drift error <= 1/x, x = R/h.
assert (2/pi).sqrt()+6*X*(-(A(".27")*X)**2/2).exp() < 1
assert A(".98")/5-A(1)/256 > A(".18")
assert A(".98")-1/X > A(".95")
assert A(".9")*A(".33") > A("1.4")/5
cost = (34+A("1.4")**2/A(".36"))/A(".77")
assert A("1.4")*A(".18")*256-cost-A(".001") > 6
assert A("1.4")*A(".95")*X-cost-A(".001") > 6
assert A("1.4")+cost/(t*X) < A("3.3")
print("AWC3 exterior debit coefficient", cost)
