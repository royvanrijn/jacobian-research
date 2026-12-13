"""Directed scalar checks for the path comparison RA1–RA3. Use python-flint."""
from flint import arb as a, ctx

ctx.prec = 256
pi = a.pi()
f = 1/(2*pi).sqrt()
p, h = a(".00002"), a(".008")
r = (1-h*h).sqrt()
g, q = a(".00007"), a(".0000083")


def path_charges():
    assert h/(1+r) < a(".0041")
    for R, cap in [(a("2.35"), 4600), (a(7), 14000), (a(12), 24000)]:
        assert (-R*p-p*p/2).exp() > a(".999")
        z = (4-2*p*(2*R+h)-2*p*p)/4
        assert 2*(1-(1+z)*(-z).exp()) > a(".06")
        k = sum((-(a(i)/100+a(".0041")*(R+a(".0001")))**2/2).exp()
                for i in range(1, 101))/100
        assert 2*pi*R/(a(".06")*a(".999")*f**3*k) < cap
        ball = (-(1+a(".0041")*(R+h+p))**2/2).exp()
        assert ((h+p)*(R+h+p)).exp() < a("1.11")
        assert a("1.11")*4*pi**2*h/(a(".12")*f*ball) < cap
    loss = (a(".67")+4*a(".21"))/(2*pi)+1-a("-.005").exp()+(-a("2.35")**2/2).exp()
    assert loss+(pi*a("2.35")*a(2).exp()*g+4600*q)*f+p < 1/a(3)
    print("RA1 return, component and direction estimates passed")


def diagonal():
    assert (-20*p-p*p/2).exp() > a(".999")
    k = (-(1+a(".0041")*(20+p))**2/2).exp()
    assert a(".06")*a(".999")*f**3*k > a(".002")
    assert 2/(2*pi)*(40/a("1.9"))**2/a(".002") < 80000
    assert 80000*a(".035")*p**2 < a("1e-5")
    assert 1/(8*pi)-a("1e-79")-a("1e-5")-3*(2*p+4*a(".00085"))/(pi*a("1.9")**2) > a(".038")
    print("RA1 omitted squares and strict reserve passed")


def short_lens():
    lower = 1/a(3)-a(".19")*h.asin()
    assert lower > a(".331")
    assert 1-(-25/(8*pi*pi)).exp() < a(".272")
    assert a(".331")-a(".272")-(-a("2.5")**2/2).exp() > a(".015")
    assert 22*h/(1+r) < a(".09")
    print("RA3 exterior source at both ends of a short lens passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    path_charges()
    diagonal()
    short_lens()
