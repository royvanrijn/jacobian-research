"""Directed scalar margins for the small-angle extremum argument WR1–WR10."""

from flint import arb, ctx


def verify():
    if not __debug__:
        raise RuntimeError("Run without -O")
    ctx.prec = 160
    one = arb(1)
    pi = arb.pi()
    phi = 1/(2*pi).sqrt()
    theta = arb("1e-90")
    h = theta
    a = arb("4e-27")
    d = arb("3e-42")
    # Continuation from the growing disk. Use e/h <= 1.01.
    assert 4000**3 == 4**3*10**9  # (4e-27)^3 = 4000^3 * 1e-90
    assert 2*arb("1e68").log() > 17**2
    assert 6*phi+1 < 4 and 4*(421000*theta).sqrt() < d
    lam = arb("2e-21")
    assert d.sqrt()+theta < lam
    cost = 4*3*10**7*d.sqrt()*lam+1100*3*10**6*lam+819200*arb(-800).exp()
    assert cost < arb("7e-12")
    assert 2*2*10**5*cost*arb("1.01") < arb(".0001")
    assert 6/arb(26).sqrt()-arb("1.01") > arb(".16")
    assert arb(".002")*arb("7.11") < arb(".015")
    assert 2*(one/5).atan() < pi/6
    m = arb("-84.5").exp()
    assert 6*10**5*m < arb("1e-14")
    # exp(-18/h^2) <= h^2/18.
    assert one/100-7*h/18-2*arb(".0001")-10**27*m > 0
    # WR3 and WR4.
    U = arb("1e-47")
    R = (arb("1.6")*(1/U).log()).sqrt()
    assert (4+6000*40)*a*a < U and R > 13
    assert arb(-1).exp()/(2*pi) > one/30
    assert h*h*(R+2)**2 < arb(".001")*R**2
    assert (h+2*a)*(R+3) < arb(".001")*R**2
    assert 30*h/(8*pi) < 2
    assert (U.sqrt()*R+U/2).exp() < 2 and 2*2*pi*30*R+2 < 500*R
    extra = (500*R*(arb(".002")*R**2).exp()*U+(-R**2/2).exp())/U.sqrt()
    assert extra < arb("1e-11")
    # WR5 and WR6. Uniform monotonicity of R U^b for b >= .1.
    assert arb(".8")/R**2 < arb(".1")
    assert phi*arb("-.125").exp() > one/3
    assert (1-arb(".96")**2)*R**2/2-one/2 > 5
    assert (one+5)*arb(-5).exp() < one/2
    assert arb(".01")/(4*pi**2)*arb("-.5").exp() > arb(".0001")
    assert arb(".0001")*(-arb(".47")*R**2).exp() > U
    assert 8*U**arb(".1") < arb(".001")
    assert arb(12).sqrt()+6*U**arb(".9") < 4
    # WR7. Two shifts, two truncated linear terms, one area loss.
    p = U**arb(".2")
    assert 6*R*p < arb(".000001")
    assert (3*R*p).exp()-1 < 6*R*p
    error = 2*(8*(6*R+11)*p+(2*R+3)*U.sqrt()+2*U**arb(".24")+U**arb(".222"))
    error += (2*pi).sqrt()*(U**arb(".24")/2+U**arb(".222"))
    assert error < arb("1e-6")
    assert U.sqrt()+d.sqrt()+100*a < arb("1e-15")
    assert (8+arb(".87")+arb(".000002"))/phi < 30
    assert 10+phi*30**2/2+4*30 < 1000
    assert error+(2*pi).sqrt()*(extra+arb("1e-15"))+4000*U.sqrt() < arb("2e-6")
    # WR8 and WR9. Error in the sum of three vectors. exp(-x) <= 1/x.
    assert 3*(1000*U.sqrt()+arb(".000002")) < arb("1e-5")
    assert 6*h+2*(arb(".00001")/pi+200*h+1600*h*h) < arb(".00003")
    assert 300*U.sqrt() < arb(".01")
    assert phi*arb(-2).exp() > arb(".05")
    assert phi*arb("-.2").exp() > arb(".32")
    assert arb(".08")*arb(".05")*arb(".32")/(2*pi) > arb(".0001")
    assert one/10001 > arb(".00003")
    print("WR1–WR10 scalar margins passed.")
    print("WR4 normalized error <=", extra.upper())
    print("WR7 normalized error <=", error.upper())


if __name__ == "__main__":
    verify()
