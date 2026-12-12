"""Scalar checks for FA1–FA7 and the exclusion of extra central interfaces."""
from flint import arb, ctx


def verify():
    if not __debug__:
        raise RuntimeError("Run without -O")
    ctx.prec = 128
    one = arb(1)
    pi = arb.pi()
    phi = 1/(2*pi).sqrt()
    # FA1. Velocity bounds and cost of moving the density.
    d = arb(".003")
    v = arb(".024")
    r = arb(".001").cos()
    assert 3*arb(".251")/(2*pi) < arb(".120")
    assert one/3-d-2*d*d-arb(".120") > arb(".2")
    assert 5*arb(2).sqrt() < 8
    assert 2/(1-v)+8*v/(1-v)**2 < arb("2.4")
    assert 1/(1-v)+8*v/(1-v)**2 < arb("1.24")
    assert 5/(1-v) < arb("5.13")
    assert 2*one/3-2*(d+arb(".62")*v)**2 > arb(".65")
    assert 4+2/((1+r)*arb(".65")) < 7
    assert arb("7.61")+arb("2.4")*7 < 25
    assert 3*arb(".001")/(2*pi) < arb(".0005").sin()
    # FA2. Midpoint density, displacement moment and physical error.
    e = arb("1e-6")
    b2 = 1-e**2/4
    cap = arb("1e-4")
    z = cap+5*e/2
    assert ((-z-z*z/2)/b2).exp() > arb(".99")
    assert ((cap+e*e/8)/b2).exp() < arb("1.01")
    assert e/(2*b2) < arb(".01")
    assert arb(".99")*(1-arb("-12.5").exp()-1/(2*pi)) > arb(".83")
    assert arb("1.01")*arb(".005").exp()*(pi/2).sqrt()/arb(".99")**(3*one/2) < arb("1.3")
    assert 101*cap*pi.sqrt() < arb(".02")
    assert arb(".81")/(2*3*arb("1.3")) > one/10
    assert (one/4-arb("-4.5").exp())*2*pi*b2 > 1
    # FA3–FA4. Large and small radius tests.
    assert 2*arb(100).log() > 9 and 2*arb("1e143").log() < 26**2
    assert arb("-0.000101").exp()/(2*pi) > one/7
    a = 4000*arb("1e-8")
    assert a/2 < cap/2
    assert 4000**3*arb("-.5").exp()/22400 > 421000
    assert arb(".002")*cap**2*arb("1e22")*26/729/5600 > 421000
    assert 26*2*a < arb(".003")
    # FA5–FA7. Truncation, arclength and the common shift.
    assert arb(".98")/(2*pi) > arb(".1") and 3/(2*pi) < arb(".5")
    assert 3*phi/2*arb(".003").exp() < 2
    assert phi*arb("-.405").exp() > arb(".25")
    assert 48*phi < 20
    assert (2*phi+one/2)*arb(30).sqrt()+(6*phi).sqrt() < 12
    assert 24**2*10 == 5760
    assert (43+5760)*4000**2 < 10**11
    # KC1 and KC7. Three length ranges, with M < 26.
    sigma = arb("1e-24")
    t = arb(".26")
    assert 26**2/(2*(1+r)**2) < 200
    assert (200*sigma**2).exp() < 2
    assert 2*phi*(-one/2+200*sigma**2+pi**2*t/4).exp() < 1
    for x in (t, one):
        assert (2*pi*x).sqrt()*(-x).exp()*(1+x*x/4) > arb("1.001")
    assert phi*arb(-2).exp() < arb(".054")
    assert arb(".73")/8-arb(".054") > arb(".03")
    assert 4*pi**2*arb(".03")/400 > arb(".02")**2
    # The upper bound on the deficit increases faster than theta^(1/4).
    assert 26**2*(1-r)/(8*(1+r))+(arb(".02")*26+arb(".02")**2)/(1+r)+one/2 < 1
    assert 2*arb(".01")*arb(-1).exp()/(4*pi**2) > arb("1e-4")
    theta = arb("1e-30")
    assert 10**11*theta**(2*one/3)+2*10**22*theta < arb("1e-4")*(10**22*theta)**(one/4)
    print("FA1–FA7 and the inner-half exclusion: scalar margins passed.")


if __name__ == "__main__":
    verify()
