"""Directed scalar checks for BA1–BA2. Run without -O using python-flint."""
from flint import arb as a, ctx

ctx.prec = 256
pi = a.pi()
f = 1/(2*pi).sqrt()
p, h = a(".00002"), a(".008")
r = (1-h*h).sqrt()
g, q = a(".00007"), a(".0000083")


def phi(x):
    return f*(-a(x)**2/2).exp()


def fork():
    alpha = 20*h/(1+r)
    assert alpha < a(".081")
    assert (f+alpha*(a(".5")+alpha*f))/r < a(".444")
    assert 1-21*a(".444")*h-2*phi(21)/phi(20) > a(".92")
    assert 21*a(".444")*h/a(".92") < a(".082")
    assert (p*p+42*p)/(1+r) < a(".001")
    assert a(".25")*a(".999")-a("2.2")*a("1.001")*a(".082") > a(".06")
    assert a(".25")-a("2.2")*a(".082") > 0
    assert 8*a(".999")*(a(".5")-h.asin()/(2*pi)-2*phi(20)/20) > 3
    crude = a(".252")*p**2+a(".34")*3*f*p+a("1e-79")
    assert crude < q and crude < a(".119")*g
    assert a(".06")*a(".92")*phi(3)/(2*pi*4) > q
    print("BA: conditional tail ratio, split surplus and four germs passed")


def k(t):
    return (-(a(".5")+a(".0041")*(t+a(".0001")))**2/2).exp()


def charges():
    assert h/(1+r) < a(".0041")
    for R, cap in [(a("2.35"), 2700), (a(7), 8100), (a(12), 15000)]:
        z = (4-2*p*(2*R+h)-2*p*p)/4
        assert 1-(1+z)*(-z).exp() > a(".25")
        density = (-(1+a(".0041")*(R+a(".0001")))**2/2).exp()
        assert 2*pi*R/(2*f**3*a(".999")*a(".25")*density) < cap
        assert pi*R*a("1.002")*40*pi/(k(R)*f) < cap
        assert 4*pi**2*h*(a(".219")*(R+a(".3"))).exp()/(k(R+a(".22"))*f) < cap
    loss = (a(".67")+4*a(".21"))/(2*pi)+1-a("-.005").exp()+phi("2.35")/f
    assert loss+(pi*a("2.35")*a(2).exp()*g+2700*q)*f+p < 1/a(3)
    for R, cap in [(a(7), 9000), (a(12), 16000)]:
        factor = (a(".02")*(R+a(".02"))).exp()*2*pi*(R+a("1.02"))
        assert (1/f+2*f)*factor/(f*a(".92")*a(".06")) < cap
    print("BA: returns, extra interfaces and stopping radii passed")


def closing():
    b = a("5.75")
    assert a(".06")*a(".92")*phi(b)/(2*pi*(1+b)) > a(".035")*p**2
    tail = 6/pi*(2*(b+1/b)+1/b)*phi(b)
    assert tail < a("1e-6")
    assert 1/(8*pi)-tail-3*(2*p+4*a(".00085"))/(pi*a("1.9")**2) > a(".038")
    assert (b-a(".1"))**2-a("4.2")**2 > 4
    density = (-(1+a(".0041")*a("4.2001"))**2/2).exp()
    assert a(".1")*2*a(".999")*a(".25")*f**3*phi("4.2")*density > a("1e-9")
    assert k(4)*phi(4)*f/(16*pi) > a("1e-9")
    print("BA: diagonal reserve, endpoint visits and extra paths passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    fork()
    charges()
    closing()
