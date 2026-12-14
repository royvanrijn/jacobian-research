"""Ball arithmetic for GD1-GD6. Run with Python and python-flint."""
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 120
pi = A.pi()
c = 1/(2*pi).sqrt()
h = A(".368")
r = A(".93")
D = A(".0004")
price = A(".0033")
b = A("1.43")
l = A("1.8")
y = A("1.442")
angle = pi/12


def phi(x):
    return c*(-A(x)**2/2).exp()


def Phi(x):
    return (-A(x)/A(2).sqrt()).erfc()/2


def defect(radius):
    return D*(A(radius)**2/2).exp()


def strip():
    assert 1-r**2 < h*h and 2*c < A(".8")
    assert ((A(".015")*h*h)**2/2).exp() < A("1.001")
    assert phi(A(".015")*h*h) > A(".398")
    assert (A(".5")-A("1.001")*D/A(".002"))*A(".398")*A(".009") > 2*D
    assert A(".8")*A(".009")+A(".004") < A(".012")
    assert 2*D*(A(".8")/A(".398")+A("2.002")) < price


def center():
    v = 2*defect(5*h)
    g = v*(5*h*h/r+(-A(".5")).exp()/r)
    assert v+price*h < A(".0056") and g < A(".0061")
    lower = 2*phi(".016")*Phi("-.032")
    assert lower*A(".016") > A(".0056")
    assert (2*c*c*A(".016")+g)/(lower-g) < A(".03")
    assert A(".032")/r < A(".04")
    assert A(".016")/r < A(".018")
    assert 2*Phi(-5*r*angle.sin())+defect("2.4")+price*h/2 < A(".5")


def seeds():
    assert l*A(".866")+y/2-b > A(".849")
    assert (l*l+y*y).sqrt()+b < A("3.737")
    # Minimum and maximum distances to the near side, physical radius,
    # lower bound for distance to second side.
    for a, end, R, other in [(".012", ".05", "2.14", "1.25"),
                             (".05", ".25", "2.61", ".849"),
                             (".25", ".75", "3.16", ".849"),
                             (".75", None, "3.737", ".849")]:
        if end:
            offset = (b*b-(y-A(end))**2).sqrt()
            assert (l+offset)**2+A(end)**2 < A(R)**2
            if a == ".012":
                assert (l-offset)*A(".866") > A(other)
        assert Phi(-r*A(a)/h)+Phi(-r*A(other)/h)+defect(R)+price*h/2 < A(".5")


def expansion():
    k = A("3.88")
    assert b/h > k
    C = A("1.14")
    v = (k*k-C).sqrt()
    assert C/(1+v/k) < A(".59")
    # Truncation costs relative to phi(0)/k, using Mills' bound.
    assert (v-A("1.5")*price*h) > A(".95")*k
    tail = (-k*k/2).exp()+(-(A(".95")*k)**2/2).exp()/A(".95")
    assert (C-1)/2 > (3+45/k**2)/(8*k**2)+4*A(".59")**3/(6*k**2)+tail
    assert c*(A("1.5")-4*A("1.5")**3*(price*h)**2/6) > A(".5")
    assert b*b > C+3*b*price and v > A("1.5")*price*h
    assert C+6*b*price < A("1.169")
    length = (l*l+y*y).sqrt()
    theta = (y/l).atan()
    assert theta > (pi/3+angle)/2 and theta < pi/3
    assert (y*angle.cos()-l*angle.sin())**2+(length*(1-r)/(1+r))**2 < b*b-A("1.169")
    assert length < A("2.4")


def spectator():
    assert 5*angle.cos() > A("4.82")
    assert (4*(r*A("4.82")-A(".06"))-8).exp() > 10000
    assert (1-D*h*h)/(pi/2+h) > A(".5")
    assert (1-A(".0007"))*A(".5") > A(".024")
    assert (A(".04")-A(".03"))/((1+A(".04")**2)*(1+A(".03")**2)).sqrt() > A(".0099")
    assert 10*pi/A(3).sqrt()*(1+A(".03")**2).sqrt() < 19
    assert angle.cos() > A(".96")
    a = A("4.648")
    for s in map(A, ("3.3", "4.7")):
        lower = A(".027")*((A(".96")*s-A(".05"))*a-(s*s+A(".0025"))/2).exp()
        upper = 19*(A(".1")*a).exp()+2*(2*pi*(a+1)+2/c+3)
        assert lower > upper


def first_weight():
    assert 6*c*Phi(A(".001")/A(3).sqrt()) < A("1.2")
    assert D*h*h/A("1.2") < A(".001")
    assert A("1.2")*A("5.5e-8") < D*D/A("2.4")
    assert A("5.5e-8")*(1-A(".98")**2)**2 > A("8.62e-11")


strip()
center()
seeds()
expansion()
spectator()
first_weight()
print("GD1-GD6 passed: distance, price, dilation, flux and first-weight bounds")
