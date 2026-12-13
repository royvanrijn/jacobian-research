"""Directed bounds for the collective flux estimate and all lens lengths."""
from flint import arb as A, ctx

ctx.prec = 160
pi = A.pi()
f = 1/(2*pi).sqrt()
h, p = A(".008"), A(".00002")
r = (1-h*h).sqrt()
L = A("2.9")
z, eta, slope = A(".925"), A(".459"), A(".085")
C, c, mu = A("4.235"), A("3.716"), A("1.096")
B = C-2+2*mu


def tail(x):
    return (x/A(2).sqrt()).erfc()/2


def density_ratio(x):
    return (-x*x/2).exp()


def constants():
    assert (h*h*22**2/(2*(1+r)**2)).exp() < A("1.004")
    assert r > A(".99")
    flux = L*(A(".5")+A(".923")*L/(4*pi))
    area = (L*L/32).exp()/(8*pi*pi*r)
    loss = area*flux*A("1.004")*4/(3*A(".75")*f)
    assert loss < A(".153")
    assert tail(z) < A(".331")-A(".153")
    assert f*density_ratio(A(1))/4 < A(".061")
    assert tail(z)-A(".061")*(L/2)**2 > 0
    assert (21+p)*h/(r.sqrt()*(1+r)) < slope
    assert 20+p+L*h < 21
    assert 1/r.sqrt() < A("1.001")
    assert A(".1")-A("5.2")*h/r-p > 7*h
    assert (A(".46")*r.sqrt()-eta)*density_ratio(z+2) > (
        A("1.642")*density_ratio(5*r)/A(".995"))
    a = A(".884")
    assert (-slope*L/2).exp() > a
    assert 2-A(".48")*(1+a) < mu
    assert A(".96")*(4*a+(1+a*a)/2) > C
    assert A("1.92")*(1+a*a)+A(".96")*a > C
    assert A("1.92")*(1+a*a)+A(".96")*a*density_ratio(L/2) > c
    print("Removed probability upper bound", loss)


def baseline():
    first = 2*(2*B*eta).sqrt()
    assert first*(-z*z/4).exp() > 2*mu
    end = A("1.99")
    assert A("1.001")*end < 2
    n = 4000
    step = end/n
    value = A(0)
    for i in range(n):
        lo, hi = i*step, (i+1)*step
        d = first*(-hi*hi-(z+A("1.001")*hi)**2/4).exp()-2*mu*density_ratio(lo)
        value += d*(-slope*hi).exp() if d > 0 else d*(slope*hi).exp()
    value = 2*f*step*value-4*mu*(slope**2/2).exp()*tail(end-slope)
    assert value > A("-.642"), value
    print("Two directions of the convolution comparison", value)


def pair(d):
    mass = tail(z)-A(".061")*d*d
    t = A(2).sqrt()*(1-2*mass).erfinv()
    separate = (1+(-2*slope*d).exp())*density_ratio(z)
    together = 4*(-slope*d-d*d/8).exp()*density_ratio(t)
    return eta*separate.max(together)


def H(x):
    return 1-2*tail(x)-2*f*(1-density_ratio(x))/x if x > 0 else A(0)


def all_lengths():
    e0 = (eta/B).sqrt()*(-z*z/4).exp()
    worst = A(10)
    running = A(0)
    for i in range(1, 1451):
        lo, hi = A(i-1)/1000, A(i)/1000
        weight = (-2*slope*hi).exp()
        last = pair(hi)
        running += last
        payment = weight*running/i+(1-weight)*last
        upper = weight*H(hi)+(1-weight)*(1-2*tail(hi/2))
        t = (2*r).sqrt()*lo
        lower = (weight*H(t)+(1-weight)*(A(".5")-tail(t)))/(slope*hi).cosh()
        surplus = B*(lower-e0).max(A(0))**2
        margin = payment-A(".642")-B*e0**2-(C-c)*upper+surplus
        assert margin > A(".03"), (i, margin)
        worst = worst.min(margin)
    print("1450 intervals through 1.45h, smallest lower margin", worst)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    constants()
    baseline()
    all_lengths()
