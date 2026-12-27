"""Directed scalar checks for CWF1-CWF5. Run with python-flint and assertions."""
from flint import arb as R, ctx
from check_three_cell_relative_width_flow import rates

ctx.prec = 120
pi = R.pi()
root = pi.sqrt()
h = R(".368")
d = h*h
X = 5/h
r = R(".93")
k = R(".65")
eta = R(".00005")
ch = 3/(8*root)


def angular():
    A = R(200)
    assert 2*r*k*X**2 > A
    assert (2*r*k).sqrt() > R("1.09")
    # Scaled Bessel integral and reflected Taylor coefficient.
    assert (1-R(1)/48)/2 > R(".489")
    assert (R(3)/R(2).sqrt()).erf()/(2*pi).sqrt() > R(".39")
    assert 1/(2*(pi*R(".489")).sqrt())+A.sqrt()*(-R(".12")*A).exp() < R(".41")
    assert 1/(2*pi**2*R(".489"))+A*(-R(".12")*A).exp() < R(".105")
    assert R(9)/8*R(".105")/R(".39") < R(".31")
    assert R(".62")*(1+R(2).sqrt()*R(".00625")/R(".24375"))**2 < R(".67")
    assert 1-(pi*(R(2)/3-(R(2)/3).sqrt()/2)).cos() > R(".3")
    # M at unit scaled distance.
    c = pi**2/2
    assert root/c.sqrt()*c.sqrt().erf() - (1-(-c).exp())/c > R(".58")
    a0 = 2*r*k*25*(R(".00625")/h)**2
    fraction = 1 - R(4)/3*(-(79-pi**2/3)*a0).exp()
    assert fraction*R(".58")/(4*R(".41")) > R(".10")
    assert (R(".58")-R(16)/(3*79*R(1).exp()))/(4*R(".41")) > R(".33")
    assert R(".38")*(R(2)/3).sqrt() < R(".33")
    assert R(".38")**2/(4*R(".10")*R("1.09")) < R(".34")
    assert 2*R(".67")/R("1.09") < R("1.23")


def exterior():
    # Probability of the two discarded angular-normal tails and lower radii.
    b = r-k
    small = 4*(-(r*X)**2).exp() + 2*(-(b*X)**2).exp()
    assert R(".5").erf() > R(".52")
    assert small*X < R(".0001")
    assert R(".52") - 1/(25*root) - R(".0001") - 2*eta/5 > R(".46")
    assert R(".52") - 1/(X*root) - R(".0001") - 2*eta*h > R(".46")
    assert R(".38")*R(".46")*X - R(".34") - R("1.23") - R(".001") > R(".8")
    # Far radii. All products of powers and exponentials decrease from X.
    u = 1/k-1
    assert 1/b+(1+1/u)*(-((u*u-b*b)*X**2)).exp() < 4
    assert 1+R(4)/3 < R("2.34")
    assert (2*r*k*X**2).sqrt()/R(".39")*(-R(".3")*2*r*k*X**2).exp() < (-(b*X)**2).exp()
    assert 4*(4*R("2.34")+1) < 42
    assert 42*X*(-(b*X)**2).exp() < R(".001")
    assert 2*ch*42/25*X*(-(b*b-R(".125")*d)*X**2).exp() < R(".0002")
    # Balance loss from the exterior.
    assert (5+R(".1"))*R(-25).exp() < R("8e-11")


def sparse():
    assert 158*R(".026")**2 < R(".107")
    assert 3*(-R(".5")).exp()/(2*pi*root)*min(r,1/R(2).sqrt()) > R(".114")
    assert R(".107")/2*(1+R(".107")*d/(2*R(".13")-R(".107")*d)) < R(".058")
    assert pi/8 < R(".4")
    assert root/(2*R(".8").sqrt()) < 1 and 2/R(".8") < R(1).exp()
    assert max((R(".116")*d).exp(), h/5*R("2.9").exp()) < R("1.35")
    cross = 8*ch/R(".07")*R("1.35")
    assert cross < 33 and 33 + 6/root + 2 < 39
    assert 2+root/(2*r)**R("1.5") < 3
    assert 60*eta/R(".02") <= R(".151")
    assert R(".114")-10*eta-R(".07")-R(".02") > R(".023")
    # Resolvent and localized charges.
    s = R("1.125")
    assert (s/pi).sqrt()*16*(-R("2.5")).exp() < R(".8")
    assert R("2.4")+2*(s*R(".75")*R("6.75")).sqrt() < R("7.5")
    assert R(".75")*(R(".926")/R(".676"))**2 < R("1.41")
    assert 1/R(".676") < R("1.48")
    assert 2*s.sqrt()/root < R("1.21")
    assert 1/(s*(2-s)).sqrt()-1 < R(".008")
    assert 39*eta*(2*(R("1.48")*h+R("1.41")*R("7.5"))+
                   4*R("1.21")*R(".008")/R(".23")) < R(".045")
    assert 39*eta*4*R("1.21") < R(".01")


def finish():
    assert R("1.125")/(1+R(".926"))+R(".25")*R("1.125").sqrt() < 1
    assert R("1.01")*R(".916")+R(".045") < R(".98")
    assert R("1.002")*R(".99")+R(".0002")*2/R(".23") < 1
    assert 502*R("8e-11") < R(".5")*ch
    assert 102*eta*h**3 < R(".02")*ch
    assert R(".026")*(1-R(".98")**2).sqrt() > R(".00517")
    assert eta*(1-R(".98")**2) >= R(".0000019799")
    assert R(".00517")**2*R(".0000019799") > R("5.29e-11")


if __name__ == "__main__":
    angular()
    exterior()
    sparse()
    rates(R(".026"), R(".916"))
    finish()
    print("PASS CWF angular, exterior drift, sparse radii and absorption")
