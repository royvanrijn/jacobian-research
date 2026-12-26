"""Directed inequalities for the common-level separation proof CL1-CL3."""
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 130
p0 = A(".58")
k = A(57) / 58


def phi(x):
    return (-x*x/2).exp() / (2*A.pi()).sqrt()


def cdf(x):
    return (-x / A(2).sqrt()).erfc() / 2


def constants():
    assert A(".38").cos() < A(".93")
    assert (-A(".431")**2 / A("1.93")).exp() > A(".9")
    assert A(2)/3 - A(".6")*A(".38")/A.pi() > p0
    # Lower and upper quantile tests by clipping at a fixed point.
    a, b = A(".806"), A(".55338")
    assert a - (a*(2*cdf(a)-1)-2*(phi(A(0))-phi(a)))/p0 > A(".38")
    assert b + 2*(phi(b)-b*cdf(-b))/p0 < 2*A(".591")
    t = A("2.58")
    assert t/58 + 2*(phi(t)-t*cdf(-t))/p0 < A(".05")
    assert A(".06")/A(".93") < A(".065")


def upper(z, q, a, b):
    # Exponential residual integrated on [0,a] and [b,infinity).
    e = (z*z/2).exp()
    mass = 2*cdf(a)-1+2*cdf(-b)
    moment = 2*(phi(A(0))-phi(a)+phi(b))
    raw = 2*e*(cdf(a-z)-cdf(-z)+cdf(z-b))
    slope = ((z*b).exp()-(z*a).exp())/(b-a)-z
    intercept = (z*a).exp()-1-z*a-slope*a
    plus = (raw-mass-z*moment-intercept*mass-slope*moment)/p0 + intercept+slope*q
    t = A(".55338")
    cut = (-z*t).exp()-1+z*t
    minus = cut + 2*(e*cdf(-t-z)-cdf(-t)+z*phi(t)-cut*cdf(-t))/p0
    return 2*plus+minus


def row(qlo, qhi, a, b, x, y, mass):
    # Upper residual bound increases with z when evaluated on an actual law.
    for i in range(x):
        l, u = A(i)/1000, A(i+1)/1000
        assert upper(u, qhi, a, b) < 3*((l*l/2).exp()-1)+A(2)/58
    for i in range(60, y):
        l, u = A(i)/1000, A(i+1)/1000
        assert k*(2*(l*(2*qlo-A(".05"))/k).exp()+(-u*qlo/k).exp()) > 3*(u*u/2).exp()
    assert 2*(cdf(A(x)/1000)-A(".5")+cdf(A(y)/1000)-cdf(A(".065"))) > mass
    print(f"q in [{float(qlo)}, {float(qhi)}], {x+y-60} panels, mass > {float(mass)}")


if __name__ == "__main__":
    constants()
    row(A(".38"), A(".5"), A(".7356"), A("2.0338"), 950, 800, A("1.18"))
    row(A(".5"), A(".591"), A(".6625"), A("1.708"), 360, 1330, A("1.045"))
