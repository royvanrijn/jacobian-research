"""Directed scalar checks for SB1–SB5. Run alongside the C++ integral check."""
from flint import arb as R, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 100
pi = R.pi()
k = 1/R(3).sqrt()
c = 1/(2*pi).sqrt()


def Phi(x):
    return (-R(x)/R(2).sqrt()).erfc()/2


def junction():
    assert Phi(2)-R(".5") > R(".477")
    assert R(".477")*Phi(".55") > R(1)/3
    assert (R(".07")/R("1.93")).sqrt()*R("1.8") < R(".35")
    assert Phi("-.35") > R(".36")
    assert 2*Phi(-10) < R("1e-20")
    # Upper and lower first moments divided by E |Z|.
    for i in range(1000):
        high = (-((R(999-i)/1000).erfinv())**2).exp()
        low = 1-(-((R(i)/1000).erfinv())**2).exp()
        assert high-2*low < R(".46")
    assert R(".64")*R(".46")+R(".36")*(R("1e-18")-1) < 0


def exterior():
    assert k-R(".25") > R(".32") and k+R(".25") < R(".83")
    assert (-R("5.55")).exp()*(R(8).exp()-1) > 11
    assert 4*pi.sqrt()*(R(".35")**2).exp()*Phi(R(".35")*R(2).sqrt()) < 6
    assert (2*pi).sqrt()*(R(".35")**2*R("1.5")).exp() < 4
    assert 1/(1/R(".43")+1/R(".21")) > R(".14")
    assert R(".42")/R("1.84")**2 > R(".12")
    assert 4*(-R(".12")*R("13.2")**2).exp() < 5*R(".0008")*R(-12).exp()
    peak = 4/R(".24")
    assert 4*(-R(".12")*peak**2+4*(peak-R("13.2"))).exp() < 5*R(".0008")*R(-12).exp()
    assert 1/(1/R("1.83")-R(".0008"))-R("1.83") < R(".003")
    assert R(".26")*(1-R(".35")*R("-8.3").exp()) > R(".253")


def balance_and_tail():
    assert 2*c < R(".8")
    assert 2*c/(1+k*k).sqrt()+R(".9")*R(".26")/2 < R(".9")
    assert R(".9")*(R(".07")/R("1.93")).sqrt() < R(".18")
    assert k+R(".26") < R(".84") and 2*k*R(".26") < R(".301")
    assert 2*R(".84")*R(".047")+R(".001") < R(".08")
    assert 4*6*R("-42").exp() < R(".001")
    assert 4*c*R("-.5").exp() < 1 and c*R("-.5").exp() < R(".242")
    assert c < R(".4")
    total = R(0)
    for i in range(2, 20):
        v, V = R(i)/10, R(i+1)/10
        total += ((R(".83")*v).exp()-1)*(-R(".853")*V**2-R(".04")*V).exp()*(
            1-(-(R(".75")-R(".301")*V)*v).exp())/10
    assert total > R(".16")
    assert (2*pi).sqrt()*(R(".04")**2/2).exp()*Phi("-2.16") < R(".04")
    x = R(6)
    force = R(".4")*(R(".4")*x+1)*(-R(".93")**2*x*x/2).exp()
    row = R(".035")/(2*pi)*(-R(".83")*x-((R(".07")*x)**2+
                                           (R(".059")*x+R(".047"))**2)/2).exp()
    assert 2*force < row
    assert 4*(1-Phi(8))+100*(1-Phi(13)) < R("1e-10")


junction()
exterior()
balance_and_tail()
print("Junction, propagation, balance and tail inequalities passed")
