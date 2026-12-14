"""Directed scalar checks for the cyclic slope barrier. Requires python-flint."""
from flint import arb as R, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 100
pi = R.pi()
c = 1/(2*pi).sqrt()


def phi(x):
    return c*(-R(x)**2/2).exp()


def Phi(x):
    return (-R(x)/R(2).sqrt()).erfc()/2


def rotation():
    u = R(".04")
    assert 2*u/(1-u*u) < R(".08013")
    assert R(".08013")/R(".7") < R(".12")
    assert 2*phi(1) < R(".484")
    lower = R(".866")*c*(pi/3-R(".12").atan()).sin()
    assert R("1.45")*lower-R(".242")*R("1.45")**2*R(".12") > 1/pi
    assert R("1.45")*(R(".07")/R("1.93")).sqrt() < R(".28")


def tails():
    # Integral from 14 to infinity, bound plus kernel by exp(-.4s^2).
    # All cross costs together below 100s^2 times that density.
    assert R(".0336")**2/R(".08") < R(".015")
    assert R(".015").exp() < R("1.02")
    assert 2*Phi("-7.96")/c+100*(14+1/(R(".8")*14))/R(".8")*R("-78.4").exp() < R("1e-9")
    assert R(-98).exp() < R("1e-10")
    paired = R("-2.112").exp()*(R(".75").exp()-1)*(1-R("-.638").exp())
    assert R(".30")*(paired-R("-7.84").exp()/R("3.96")) > R(".01")
    # Integrate 1,s,s^2 against exp(-.48s^2).
    a = R(".48")
    j = (pi/a).sqrt()/2
    assert j < R("1.3") and 1/(2*a) < R("1.05") and j/(2*a) < R("1.35")
    x = R(6)
    cost = R("1.02")*(R("1.3")+R("1.74")*(
        R(".28")*(R("1.05")+R("1.3")*x)+R("1.74")*x*R("1.05")
        +R(".18")*(R(".28")**2*R("1.3")+R("1.35")+R("1.3")*x*x)))
    assert cost < 2*x*x
    p = (-((R(".07")*x+R(".034"))**2+(R(".0084")*x+R(".034"))**2)/2).exp()
    assert 2*x*x*(-a*(R(".93")*x)**2).exp() < R(".01")*R("-4.5").exp()*p


def central():
    assert 2*(R(".01")/(2*pi)+R("-12.49").exp()) < R(".0032")
    assert 2*(R(".01")/(2*pi)*R("-.5").exp()+R("5.2")*R("-12.49").exp()) < R(".002")
    assert R(".0032")+2*c*R(".0036") < R(".0061")
    d = 2*phi(".026")*Phi("-.052")
    assert d > R(".375") and d*R(".026") > R(".0094")
    assert (2*c*c*R(".026")+R(".002"))/(d-R(".002")) < R(".028")
    assert R(5)*R(".93")-R(".001") >= R("4.648")
    assert R(".054")/R(".93") < R(".06")
    assert (R(".04")-R(".028"))/((1+R(".04")**2)*(1+R(".028")**2)).sqrt() > R(".01")
    assert 10*pi/R(3).sqrt()*(1+R(".028")**2).sqrt() < 19
    assert (13*pi/180).cos() > R(".97")
    assert (pi/180).sin()*R("4.648") > R(".001")
    assert (12*pi/180).sin() > R(".2")
    a = R("4.648")
    for s in map(R, ("3.3", "4.7")):
        lower = R(".028")*((R(".97")*s-R(".05"))*a-(s*s+R(".0025"))/2).exp()
        upper = 19*(R(".1")*a).exp()+2*(2*pi*(a+1)+2/c+3)
        assert lower > upper
    assert Phi("-.599")+R("-3.91").exp() < R(".30")


rotation()
tails()
central()
print("Cyclic slope barrier scalar checks passed")
