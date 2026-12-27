"""Directed scalar checks for HAP1-HAP4. Requires python-flint and assertions."""
from fractions import Fraction as F

from flint import arb as R, ctx
from check_three_cell_relative_width_flow import rates

ctx.prec = 120
pi = R.pi()
root = pi.sqrt()
h = R(".368")
r = R(".93")
k = R(".4")
b = r-k
X = R(8)
ch = 3/(8*root)


def pairs():
    A = R(47)
    assert 2*r*k*X**2 > A and (2*r*k).sqrt() > R(".86")
    # Integrate the Gaussian on [0,1/2], bound the next tail
    # by its first moment and the remaining interval by its maximum.
    assert (1-R(1)/48)/2 > R(".489") and R(11)/24 > R(".458")
    assert 1-R(1).cos() > R(".45")
    tail = (-R(".458")*A/4).exp()/(2*R(".458"))
    far = (-R(".45")*A).exp()
    assert 1/(2*(pi*R(".489")).sqrt())+2*tail/(pi*A.sqrt())+A.sqrt()*far < R(".41")
    assert (1/(2*R(".489"))+tail)/pi**2+A*far < R(".105")
    assert (R(3)/R(2).sqrt()).erf()/(2*pi).sqrt() > R(".39")
    assert R(9)/8*R(".105")/R(".39") < R(".31")
    assert R(".62")*(1+R(2).sqrt()*R(".00625")/R(".24375"))**2 < R(".67")
    assert 1-(pi*(R(2)/3-(R(2)/3).sqrt()/2)).cos() > R(".3")
    assert 2*R(".67")/R(".86") < R("1.56")
    assert R(4)/3*(-(79-pi**2/3)*R(".01")).exp() < R(".7")
    assert R(16)/27 < R(".7")
    assert R("-.79").exp()/(4*R(".41")) > R(".10")
    assert R(".30")*R(".58")/(4*R(".41")) > R(".10")
    assert (R(".58")-R(16)/(3*79*R(1).exp()))/(4*R(".41")) > R(".33")


def row():
    assert 158*R(".014")**2 < R(".032")
    assert b*b-R(".032")*h*h > R(".26")
    assert 2*ch*42*R("1e-6")/X < R(".0002")
    assert 42*X*(-(b*X)**2).exp() < R(".001")
    u = 1/k-1
    assert 1/b+(1+1/u)*(-((u*u-b*b)*X**2)).exp() < 4
    a = R(".51")*r*r*X**2
    assert (1+2*root*X)*(-a).exp() < (-(b*X)**2).exp()
    assert R(".5").erf() > R(".52")
    assert 1/root+X*(4*(-(r*X)**2).exp()+2*(-(b*X)**2).exp()) < R(".57")
    assert R(".52")-R(".57")*h/5 > R(".46")
    assert R(".32")*(R(2)/3).sqrt() < R(".33")
    assert 1-R("1.65")*R(".593")-R(".0004")/R(".23") > R(".019")
    balance = (R("1.0004")+1/R(".65"))/(4*ch)
    assert balance*R("1.01") < R("3.05")
    assert balance*101*R("8e-11")/(root/2) < R(".000001")
    for t, m in [(R(".16"), R(25)), (R(".32"), 5/h)]:
        cost = R("1.561")+t*t/R(".344")
        assert t*R(".46")*m-cost-R(".000001") > R(".1")
        assert cost+R(".57")*t+R("3.05")*R(".112") < R("2.40")
        if t < R(".2"):
            assert cost+R(".57")*t+R("3.05") < R("4.79")


def local():
    assert R(".05")*(1+h*4/R(1).exp()/(root/2)) < R(".112")
    assert R(".41")*(2*R("1.25")/r).sqrt() < R(".70")
    assert R(-4).exp()+4*R(".05")*R(".70") < R(".16")
    assert R(".33")/R(".817")-R(".16") > R(".243")
    assert R(".086")*8-R(".16") > R(".243")
    assert 2*R(".243")*8*R(".84") > R("2.40")
    assert 5-2*h > 4 and (5-2*h)/h > 11
    assert 11*(2*R(".243")*R(".34")+R(".16")*R(".52")) > R("2.40")


def paths():
    slope = R(".33")/R(".817")
    assert slope-R(".08") > R(".323")
    assert slope**2/(4*R(".086")) < R(".49")
    assert R(".39")*R("1.9").sqrt() > R(".53")
    assert 1+R(".012") < R("1.02")
    assert 5*R(".2")/(1+r) < R(".52")
    # X >= 30. X/(1+floor(.012X/l)) is increasing in l.
    total = R(0)
    for i in range(1, 1500):
        l = F(i, 1000)
        eps = F(12, 1000)
        n = 1+(30*eps)//l
        ratio = min(F(30, n), n*l/((n+1)*eps))
        gain = F(323, 1000)*ratio-F(49, 100)
        if gain > 0:
            end = R(max(520, i+1))/1000
            total += R("1.06")*(-end**2).exp()*(R(gain.numerator)/gain.denominator)/1000
    assert total > R("4.97")
    print("path coefficient >", total.lower())


if __name__ == "__main__":
    pairs()
    rates(R(".014"), R(".593"))
    row()
    local()
    paths()
    print("PASS HAP angular comparison, drift, balance and both radial tests")
