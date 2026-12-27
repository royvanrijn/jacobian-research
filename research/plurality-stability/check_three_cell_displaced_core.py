"""Directed scalar inequalities for DAC1-DAC5. Run with python-flint and assertions."""
from flint import arb as A, ctx

ctx.prec = 136
pi = A.pi()
b = A(".46")
h = A(".01")
hmin = A("1e-8")
r = A(".9999")
p = A(".003")
m, M = b-p, b+p
c = (2*pi).rsqrt()
s = A(".15")


def flux():
    assert 1-h*h > r*r
    assert (pi/8).sqrt() < A(".627")
    assert (-pi**2*A(".21")**2/12).exp() > A(".96")
    assert A(".96")*A(".21")/(4*A(".41")) > A(".1")
    assert A(".75")*p*20/b < A(".1")
    assert A(".75")*r*b*b/h**2 > 200
    assert 3/(8*A(".75")**A("2.5")) < A(".8")
    assert (r.rsqrt()+A("2.4")*(h/b)**2)*r.rsqrt() < A("1.003")
    integral = (-b*b/2).exp()/b-(pi/2).sqrt()*(b/A(2).sqrt()).erfc()
    loss = A(".75")**2*A(".41")*A("1.003")*integral/A(".96")
    assert loss < A(".277")
    # The omitted normal scores and the lower radial tail.
    tail = (-((r-A(".75"))*b/h)**2/2).exp()
    assert tail < A(".0001")*h**7
    assert A(".75")*A(2).sqrt()*2*c/b*(A(-200).exp()/hmin**4+tail/h**4) < A(".0001")
    v = 2*h*(-h.log()).sqrt()/b
    assert v < A(".1") and pi**2*(A(".5")-pi**2*v*v/24) > 4
    assert 16*A(".75")*r > 11
    assert 1+2*pi.sqrt()*(pi/2).sqrt() < 6
    assert 6*h**3 < A(".0001")
    assert A(".31")*8/3/(A(".75")*r).sqrt()/b < A("2.1")
    assert A(".75")*A(".775")-A(".277")-A("2.1")*A(".005")-A(".0003") > A(".293")
    print("outer quadratic cost coefficient <=", loss.upper())


def shell():
    # Normal tails for a sector average at R/h >= 45.7.
    T = m/h
    mult = 3/pi
    assert mult*c*(1-(-T**2/2).exp()) > A(".380")
    assert mult*c/r/s.cos() < A(".386")
    # Contributions from angular distances >= .15 to D, -D' and the |Z| moment.
    arg = r*T*s.sin()
    assert arg > 6 and arg**2 > 4
    assert T*(-arg**2/2).exp() < A(".001")
    assert 2*c*T**2*(-arg**2/2).exp() < A(".001")
    assert mult*pi.sqrt()/r/s.cos()+2*T*(-arg**2/4).exp() < A("1.75")
    assert (1/s.tan()+1/A(3).sqrt())*mult/(4*r*r) < A("1.8")
    assert (1+(h/(1+r))**2)/2 < A(".501")
    assert h/(1+r) < A(".0051")
    low = (1-M*M)*(-M*M/2).exp()*A(".380")/M
    high = M*(-m*m/2).exp()*A(".387")/m**2
    norm = (1-M*M)*(-M*M/2).exp()*A(".387")/M+high
    peak = M*(-m*m/2).exp()*A(".387")/m
    terms = [
        A(".501")*(A(".386")*M+A("1.8")*h),
        A(".387")*(-b*b/2).exp()/(4*m),
        (high-low)/4+norm/2*(p/m+(p/(2*m))**2),
        -m*m*(-M*M/2).exp()*A(".380")/(2*M)+p/(2*m)*M*peak,
        A(".0051")*(1+p/(2*m))*M*A("1.75")/m,
    ]
    assert sum(terms) < A(".275")
    print("translated disk gain coefficient <=", sum(terms).upper())


def transfer():
    radius = A(".044")
    assert r*radius-4*h > p
    assert A(2)*A(-8).exp() < A(".001")
    assert 20*(-h.log()) > 16
    assert b+h*(-20*h.log()).sqrt() < A(".56")
    assert h**3 < A(".0001")
    assert A(".275")+A(".004")+h**3 < A(".28")
    # Density of the smoothed boundary relative to the radial Gaussian.
    assert (A(".56")**2/2).exp()*A(".627")/(r*b*b/2).sqrt() < 3
    assert (A(".56")**2/2-((r-A(".5"))*b/h)**2/2).exp()/h < 3
    assert A(2).sqrt()*(h**7+(h+3)*A(".002")*p) < A(".001")
    mass = 3*A(2).sqrt()/(4*pi)*A(".999")**2*(-b*b/2).exp()*(
        1/(b*b+2*h*h).sqrt()+(b*b+2*h*h).sqrt()-(radius**2+2*h*h).sqrt())
    assert mass > A(".783")
    print("smoothed mass coefficient >=", mass.lower())


if __name__ == "__main__":
    flux()
    shell()
    transfer()
