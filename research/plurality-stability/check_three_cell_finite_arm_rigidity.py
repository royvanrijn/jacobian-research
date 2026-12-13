"""Directed scalar bounds for FR1–FR3. Requires python-flint."""
from flint import arb as a, ctx

ctx.prec = 256
pi = a.pi()
f = 1/(2*pi).sqrt()
p, low, h = a(".00007"), a("1e-27"), a(".436")
g, q = a(".00024"), a(".000029")
eps = a("1e-79")


def phi(x):
    return f*(-a(x)**2/2).exp()


def truncation():
    assert 25*h/a(".902").sqrt()+p < 21 and 20+p < 21
    assert h/(1+a(".902")) < a(".23")
    # Integrals of 1 and s^2 over the upper tail.
    tail0, tail2 = phi(20)/20, (20+1/a(20))*phi(20)
    assert 9/(2*pi)*(3*tail0+tail2) < eps
    assert 3/pi*2*(2*tail2+tail0) < eps
    crude = a(".252")*p**2+a(".34")*p*3*f+eps
    assert crude < a(".119")*g and crude < q
    assert 1/phi(".5") < 3
    assert f*a(6).sqrt()*a(".5")**a("1.5")*2/3+(2*f).sqrt()+6*f*g.sqrt() < a("1.4")
    print("Finite-segment tails and crude bounds passed")


def charges():
    for R, graph, binary in [(a("2.35"), 1000, 1000), (7, 14000, 4100), (12, 2000000, 2000000)]:
        R = a(R)
        assert (-R*p-p*p/2).exp() > a(".999")
        assert (R*p+p*p/2).exp() < a("1.002")
        # Inward crossings at D>=4. Both directions, or just backward near 20.
        for D, target in [(8, ".58"), (4, ".25"), (19**2-12**2, ".81")]:
            z = (D-2*p*(2*R+h)-2*p*p)/4
            assert 1-(1+z)*(-z).exp() > a(target)
        integral = sum((-(a(i)/100+a(".23")*(R+a(".0001")))**2/2).exp()
                       for i in range(1, 101))/100
        assert 2*pi*R/(2*f**3*a(".999")*a(".81")*integral) < binary

        def k(t):
            return (-(a(".5")+a(".23")*(t+a(".0001")))**2/2).exp()

        long_cost = pi*R*a("1.002")*8*pi/(k(R)*f)
        short_cost = 4*pi**2*h*(a(".219")*(R+a(".3"))).exp()/(k(R+a(".22"))*f)
        assert long_cost < graph and long_cost/8 < binary
        assert short_cost < graph and short_cost/(16*pi**2) < binary
    print("Return and component charges passed")


def widths():
    delay = g/phi("2.37")
    assert delay < a(".02")
    assert (2*delay.sqrt()+6*g).asin() < a(".21")
    assert (6*g/a(".1")).sqrt().asin() < a(".21")
    missing = (a(".67")+4*a(".21"))/(2*pi)+1
    missing += -a("-.005").exp()+(-a("2.35")**2/2).exp()
    assert missing+(pi*a("2.35")*a(2).exp()*g+1000*q)*f+p < 1/a(3)
    assert 50*g < phi("2.37")
    assert (a(".02")*a("12.02")).exp()*50/f < 160
    assert (2*a(".02").sqrt()+6*g).asin() < a(".30")
    assert a(".06").sqrt().asin() < a(".30")
    assert a(".30")/a(".30").sin() < a("1.02")
    assert a("1.02")*a("1.4")*a(3).sqrt() < 3
    assert (a(".49")/2).exp()-1 < a(".49")*a(".65")
    for R, floor, c in [(7, a("1e-7"), 800), (12, low, 900)]:
        R = a(R)
        assert phi(R)/f < a(".00025")*floor
        outer = 1/f+2*f
        assert outer*a(".00025") < a(".001")
        cost = pi*R*a(2).exp()+a(".65")*R*a(".30")+10+R
        cost += (a(".4")*103**2+5000/f)*g+160*outer
        assert cost < c
        assert 1/f+(R+1/R)*a(".00025") < 3
    print("First hits, separation and signed widths passed")


def cancellation():
    assert a("1.4")*a(2).sqrt()/f < a("5.1") and 1/f < a("2.51")
    assert a("1.4")*a(3).sqrt() < a("2.5") and 2*f < a(".8")
    assert 900*a("1e-7") < a(".056")
    assert 800*7 == 56*100 and 4100*7 == 287*100
    assert 14000*a(".00002") < a(".287") and 2000000*a("1e-7") < a(".287")
    dx, dy, dc = map(a, (".056", ".287", ".001"))
    b = a(".34")*a(".8")*a("2.51")
    assert a(".119")-b*dx > a(".080") and 1-b*dy > a(".80")
    assert a(".252")+a(".34")*a(".8")*a("2.6")+b*dc+eps/low**2 < 1
    assert a(".34")*(a("2.5")+a(".8")*a("5.1")) < a("2.24")
    assert a(".080")*29**2 > 1+a("2.24")*29
    assert (1+a("2.24")**2/a(".32"))/a(".8") < 21
    assert dx*29**2+dy*21+dc < 54
    assert 12*a("1e-7") < 7*p
    assert 1+p*(10+a("2.4")*3*a("2.51")**2*54) < a("1.18")
    assert p*(11+a("2.4")*3*a("5.1")**2) < a(".014")
    assert p*(19+a("2.4")*3*a("2.6")**2) < a(".0048")
    centered = f*a(6).sqrt()*a(".5")**a("1.5")/6
    centered += (f*a(-1).exp()/128+a(".02")**2*2*f).sqrt()+6*f*29*p
    assert a(3).sqrt()*centered < a(".18")
    assert a("1.5")*a(".062")/(pi*a("1.9")) < a(".016")
    assert a(".119")-a(".34")*(a("1.18")*dx+a(".014")) > a(".091")
    assert 1-a(".34")*a("1.18")*dy > a(".88")
    assert a(".016")+a(".34")*(a("1.18")*dc+a(".0048"))+eps/low**2 < a(".019")
    assert a(".34")*(a(".18")+a(".0021")) < a(".064")
    assert a(".091") > a(".019")+a(".064")
    assert (a(".019")+a(".064")**2/(4*a(".091")))/a(".88") < a(".035")
    d = dx+dy*a(".035")+dc
    assert a("5.1")+a("2.51")*d+a("2.6") < 9
    assert (a(".4")+a(10).sqrt())*p+(6*p**2+9*p)*(f+a(".5")) < a(".00085")
    assert 1/(8*pi)-eps-3*(2*p+4*a(".00085"))/(pi*a("1.9")**2) > a(".038")
    assert (f*(d+3+a(".8")*9)+1)*low < a("1e-25")
    print("Displacement cancellation and strict reserve passed")


def scores():
    err = a("1e-25")
    assert a("1e-7")*a("1.1")*6 < a("1e-6")
    assert a("1e-12")*a("-12.5").exp()/2800 > err
    assert a("1e14")*a("12.5").exp()*err < a("3e-6")
    assert 2*(a("3e-6")+low*a("1e7")) < a("7e-6")
    t = 2*a(".902")*a(".00005")/h
    assert t*phi(t)/2 > a(".00003")
    err = a("1e-21")
    assert a("1e-10")*a("-12.5").exp()/2800 > err
    assert a("1e14")*a("12.5").exp()*err < a(".027")
    assert a(".9")*phi(".9")/2 > a(".10")
    assert 2*a(".027")+a(".34e-4") < a(".10")
    assert a("1e8")*a("12.5").exp()*err < a("3e-8")
    assert (1-a("-2e-20").exp())/3 > err
    assert 4*(14*a("1e-45")).sqrt() < err
    print("Fixed-disk score test and uniform moment cutoff passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    truncation()
    charges()
    widths()
    cancellation()
    scores()
