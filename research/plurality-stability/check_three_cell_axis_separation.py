"""Directed scalar checks for AS1-AS5. Uses python-flint without -O."""
from flint import arb, ctx

ctx.prec = 256
a = arb
pi = a.pi()
phi = 1/(2*pi).sqrt()
h = a("1e-23")
r = 1-h*h
P, pmin = a(".00007"), a("2e-13")
g = a("1e-6")
tail = a(-50).exp()


def separation():
    regret = 421000*h
    assert 4*regret.sqrt() < a("1e-8")
    for x, depth, b in [(1, ".00006", ".000029"), ("3.61", ".1", ".000021")]:
        x, depth, b = a(x), a(depth), a(b)
        assert h*(1+x) < a("1e-6") and 4*h < b
        assert b*2 < depth and b*(1+x) < a("1e-4")
        assert depth*b*b*(-x*x/2).exp()/5600 > regret
    assert a(".00006")*2/a(3).sqrt() < P
    b = a("1.6")
    assert 2/r+b < a("3.61")
    assert 2*(a(3).sqrt()/2-a(".01"))-b > a(".1")
    assert (1+h*h)*a("1.5")/pi*(a("1.5")-(-a(".431")**2/(1+r)).exp()) < a(".30")
    assert b**3+3*b+9/b+15/b**3 < 28
    assert phi*28/6+3*phi/(2*b**3) < 3 and 96/b**4 < 80
    assert phi*(b-1/b)/2-3*h**2-80*h**3 > a(".18")
    assert a(".13")*a(3).sqrt()/2 > a(".1")
    assert a(-2).exp() < 1/a(6)
    assert 2*h**2/a(".005")**2 < 5/a(648)
    assert a(".14")*(r-a(".0001")) > a(".13")
    assert (a(3).sqrt()/2-a(".001"))*a(".13") > a(".1")
    assert (a(".001")/(1-a(".001"))).asin() < a(".002")
    assert (a(".0001")/r).asin() < a(".001")
    assert a(".0001")*a(".14") > 3*h
    assert (-a(9)/(2*a("1.6"))).exp() < a(".283")
    print("AS1: density, pure balls, wedge cuts and annuli passed")


def arms():
    init = a(".00025")
    assert a(".252")*P**2+a(".34")*P*3*phi < a(".119")*init
    assert ((P+a(".00006"))/(a(".5")-3*init)).asin() < a(".00028")
    assert phi*6**a(".5")*a(".5")**a("1.5")*2/3+(2*phi).sqrt()+6*phi*init.sqrt() < a("1.4")
    assert a(3).sqrt()*a("1.4") < a("2.5") and 3*phi*a(".00028") < a(".00034")
    rhs = a(".252")*P**2+a(".34")*P*(a("2.5")*g.sqrt()+a(".00034"))
    assert rhs < a(".119")*g and rhs < a("1e-7")
    assert (-10*P-P**2/2-(1+11*h)**2/2).exp() > a(".59")
    for t,s,z,c in [(".21",".5",".099",".004"),(10,104,"1.99",".58")]:
        t,z,c = a(t),a(z),a(c)
        s2 = a(s)**2 if s != 104 else a(s)
        assert ((s2.sqrt()-h)**2-(t+P+h)**2)/2 > z
        assert 1-(1+z)*(-z).exp() > c
    assert 2*a(".01")*a(".59")*(-a(".21")**2/2).exp()*a(".004")/(2*pi)**2 > a("1e-7")
    assert 4*a(".59")*a(".58")*phi**3 > 1/a(12)
    assert (P/a(".2")).asin() < a(".001")
    assert a(".06").sqrt().asin()+a(".00028") < pi/3-a(".004")
    assert pi/3+a(".00028") < a("1.1")
    print("AS2: arclength bounds and same-arm return charges passed")


def balance():
    assert (-(a(".5")+12*h)**2/2).exp() > a(".8")
    assert pi/a(".8") < 4 and (12*P+30*h).exp() < a("1.001")
    assert a("1.01")*h/(4*pi) < a(".8")/pi
    assert 20*pi*a("1.001")*4+1 < 260
    assert (a(2).exp()-1)/4 < a("1.6")
    assert a("17.6")+20+(a(".4")*103**2+5000/phi)*g < 42
    assert 260/phi < 660 and 2+2/phi < 8
    centroid = (a("1e-4")+P)/phi+a(".00028")*a(3).sqrt()/2
    assert centroid+8*tail/pmin < a(".001")
    angle = a(".0006")
    assert (1+angle)*42+10 < 55 and (1+angle)*132 < 135 and (1+angle)*660 < 670
    assert (1+angle)*a(".001")+angle*a(".87") < a(".002")
    assert angle*(a("2.8")+a("2.5")) < a(".0034")
    assert 2/(pi*(1+r)) < a(".32") and phi*3/(4*r*r) < 1
    assert (a(".32")*a(".0034"))**2 < 4*a(".01")*a(".00003")
    assert a(".119")-a(".32")*55*P-a(".01") > a(".10")
    assert 1-a(".32")*135*P > a(".99") and 1-a(".32")*670*P > a(".98")
    assert a(".32")*(a(".002")+h*h/pmin)+a(".00003") < a(".001")
    assert 3+8*phi < 10
    assert a("1.5")*phi*a(6).sqrt()*a(".5")**a("1.5")*2/3 < a(".4")
    assert (a(".4")+a(10).sqrt())*g.sqrt()+(6*g+angle)*(phi+a(".5")) < a(".006")
    assert (2*P+4*a(".006"))/(pi*(1+r)**2) < a(".0021")
    assert 1/(8*pi)-3*a(".0021") > a(".03") and a(".99")*a(".03") > a(".001")
    print("AS2-AS3: signed balance, displacement and strict remainder passed")


def fixed_disk():
    R, h, b = a(".902"), a(".432"), a(2)
    d, P = a(".00005"), a("1e-6")
    assert R*R+h*h > 1
    assert a("2.65")*a(3).sqrt()/2-a("2.2") > d
    assert a("2.5")/R < a("2.8") and a(".15")+a("2.8")*a(".01") < a(".2")
    loss = phi*(1/(2*b)+3*h*h/(2*b**3))+15*h**5*(1+R**(-6))/b**6
    assert phi*b/2*(1-(b*h/(1+R))**2/6)-loss > a(".18")
    assert a("1.5")/(pi*R)*(a("1.5")-(-a(".431")**2/(1+R)).exp()) < a(".34")
    assert a("4.2")*R-2 > a("1.78") and b*R > a("1.78")
    assert a("4.2")**2-a("2.5")**2 > b*b
    assert (-a("1.78")**2/(2*h*h)).exp() < 5*h*h/648
    assert 3*R-a(".70") > 2 and (3*R)**2-a(".70")**2 > a("2.5")**2
    assert (-a(".70")**2/(2*h*h)).exp() < a(".283")
    assert a("1.6")*(1+R)/h > 6 and (a(".70")/(R*999*6)).asin() < a(".002")
    assert a(".998")**2+a(".05")**2 < 1 and a(".14")*a(".998")*a(3).sqrt()/2-a(".12") > d
    assert (-a(".12")**2/(a("3.2")*a(".05")**2)).exp() < a(".283")
    assert 2*phi*d/a(".05")+(-2/h**2).exp() < a(".00083")
    assert a("4.86")**2/a("3.2") > 2
    assert R*a(".14")/(1-R**2).sqrt() > a(".292")
    assert R*a(".14")/(h*a("1.6").sqrt()) > a(".20")
    for t, target in [(a(".292"), a(".283")), (a(".20"), a(".324"))]:
        gain = a(3).sqrt()*phi*(-3*t**2/8).exp()*(t/2+a(".19")*t*t/2)
        assert 1/a(3)-gain/2+a(".001") < target
    assert 2*d/a(3).sqrt() < a(".00006") and a("1.6e-6")/a(3).sqrt() < P
    print("AS4: fixed disk, uniform propagation and two widths passed")

    g = a("1e-8")
    assert a(".252")*P**2+a(".34")*P*(a("2.5")*g.sqrt()+a(".00034")) < a(".119")*g
    for t, s2, step, z, c, k in [
        (".21", ".25", ".05", ".09", ".003", ".8"),
        ("10", "104", ".25", "1.4", ".4", ".035")
    ]:
        t, s2, step, z, c, k = map(a, (t, s2, step, z, c, k))
        assert (2*s2-(t+P)**2-(t+P+step*h)**2)/4 > z
        assert 1-(1+z)*(-z).exp() > c
        assert (-t*P-P*P/2-(step+(t+a(".01"))*h/(1+R))**2/2).exp() > k
    assert 2*a(".01")*a(".8")*(-a(".21")**2/2).exp()*a(".003")*a(".05")/(2*pi)**2 > g
    assert 2*a(".25")*a(".035")*a(".4")*phi**3 > 1/a(2500)
    assert (-(a(".5")+a("11.1")*h/(1+R))**2/2).exp() > a(".006")
    assert pi/a(".006") < 530 and (a("11.1")*(h/2+P)).exp() < 16
    assert 20*pi*a("1.001")*530+16*h/(4*a(".006")) < 34000
    assert 34000/phi < 86000 and a("1.0006")*86000 < 87000 and a("1.0006")*27500 < 28000
    assert 6*phi*d*(2*phi+d)+a("5.2")*a("-12.5").exp() < a(".00013")
    assert (a(".00013")+P)/phi+a(".00028")*a(3).sqrt()/2+8*tail/pmin < a(".001")
    q = phi*a(6).sqrt()*a(".5")**a("1.5")/6
    q += (phi*a(-1).exp()/128+a(".02")**2*2*phi).sqrt()+6*phi*g.sqrt()
    assert q < a(".1")
    assert a("1.5")*a(".062")/(pi*(1+R)) < a(".016") and 2/(pi*(1+R)) < a(".34")
    assert (a(".4")+a(10).sqrt())*g.sqrt()+(6*g+a(".0006"))*(phi+a(".5")) < a(".001")
    assert (2*P+4*a(".001"))/(pi*(1+R)**2) < a(".0021")
    assert a(".119")-a(".34")*55*P > a(".118")
    assert 1-a(".34")*28000*P > a(".99") and 1-a(".34")*87000*P > a(".97")
    assert a(".016")+a(".34")*a(".002") < a(".017")
    assert a(".34")*(a(".0034")+a(".1")*a(3).sqrt()) < a(".061")
    assert a(".99")*a(".03")-a(".017") > a(".061")**2/(4*a(".118"))
    print("AS5: uniform signed balance and strict comparison passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    separation()
    arms()
    balance()
    fixed_disk()
