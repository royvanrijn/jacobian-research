"""Directed scalar checks for SCM1–SCM3. Requires python-flint."""
from flint import arb as A, ctx

ctx.prec = 200
pi = A.pi()
f = 1/(2*pi).sqrt()
g, s, R = A("5e-9"), A(4000), A(1232000)
xmax = A(".0062")


def shells():
    # Allowance through 40 beyond the outer radius in ACA2.
    assert g*(R+1000) < xmax
    assert (1-20/s)/(1+20/s)*A(".04")*(1-f*(-A(32)).exp()/4) > A(".038")
    assert A("1.2")*2*f*5/A(".038") < 127
    assert 127/s < A(".05")
    assert A("1.2")*2*f*5/A(".05") < 96
    assert 4*127+96 < 610
    assert 1+3/A(".90") < A("4.34")
    assert 660/(2*f) < 830
    assert A("3.45")/(2*f) < A("4.34")
    assert A("2.4")*A("3.45") < A("8.34")
    assert A("3.45")*(1+40/s)/(2*f) < A("4.4")
    assert A("1.005")**2*(f*21*A("8.34")+A("4.4")/4) < 74
    assert 20*pi*(R+100)**3*A(-512).exp() < A("1e-100")
    assert A("4.34")*97 < 610
    assert 4*pi/3 < A("4.19") and 2*pi/3+A(".5") < A("2.6")
    assert A("8.34")+80*pi+96 < 360


def absorption():
    # Interior spoke Taylor bound at the reduced inner cutoff.
    assert 3*(A(".041").exp()/2+20*A("1.05")/(A("6.31")*s)**2) < A("1.61")
    assert A(".6")/(2*f) < A(".753")
    assert (A("6.32")*xmax).exp()-1 < A("6.6")*xmax
    assert (1+16/s)**2/(2*(1-g*g/4)) < A(".51")
    assert 830+A("1.041")*60+A("1e-30") < 894
    assert A("1.041")/f < A("2.62")
    assert A("6.31")*A("4.34")+A(".753")*A("4.19")/A(".9") < 31
    assert A("6.31")*615+A(".753")*360 < 4200
    assert A("6.31")*A("4.4")+A(".753")*pi < 31
    assert A("6.31")+A(".753")*A("4.19") < A("9.5")
    assert A("1.5")*A("6.31")+A(".753")*A("2.6") < A("11.5")
    quadratic = (A("1.61")*A("6.31")**2+A(".753")*A("6.6")*pi
                 +A(".51")*A("4.34")+3*A("11.5")**2)
    assert quadratic < 480
    assert 1-31*xmax > A(".80")
    assert A("2.62")*74 < 194
    assert 12*A("9.5")/(4*A(2).sqrt()) < A("20.2")
    assert A("20.2")**2+12*480/4 < 1850
    assert A("9.5")/A(2).sqrt() < A("6.72")
    # Eliminate the logarithm and the mixed scale in the uniform bound.
    assert 894+(4200+31*250)*xmax+31*g*s*s < 971
    assert 31*300/s.sqrt() < 148 and 2/A(1).exp() < 1
    assert 12*(1045+194) < 122**2
    assert A("20.2")+A(12*74+1850).sqrt() < 73
    assert A("6.72")*122 < 820 and A("6.72")*73 < 491
    assert 1045+410 < A(".80")*1820
    assert 74+410+491+480 < A(".80")*1820
    assert A("2.62") < A(".80")*A("3.28")
    # At most two centered radii, even paying for the whole disk.
    assert A("1.041")*2+A(".63")*pi*xmax/(2*f)+A("6.6")*xmax*A("4.34") < 3


def bound(q, T):
    x = g*q
    H = 894+(4200+31*(250+300*(q/s).log()))*x+31*g*s*s
    y = x*q.sqrt()
    z = A("20.2")*y+(12*(H+194)+1850*y*y).sqrt()
    return (H+A("2.62")*T+A("6.72")*y*z+480*y*y)/(1-31*x)-830


def sorting():
    a, b = A(38000), A(56000)
    w = A("1.44")*b
    for q, T, cap in [(w, 210, 750), (2*b+50, 2000, 5611), (R, 2000, 61181)]:
        old = 80+(2*T+1+13*g*q*q)/(2*f)
        new = bound(q, T)
        print("Old and new excess allowances", old, new)
        assert new < cap < old
    K = A("1.006")*(2*f*750+661+450*((b+20)/(a-20)).log())
    J = (1+40/a)**2*(6*f+K/(b-a))
    D = (1+106/(a-20))*(A("2.002")*J-A("1.002")*(6*f-A("2e-12")))+A("1e-27")-6*f
    print("Sorting excess", D)
    assert D < A(".179")
    z = A(".205")
    delta = A("1.003")*f*(A(3)/2).sqrt()*z/(1-z*z).sqrt()
    u = (A(".179")/A("1.4")).sqrt()
    assert (u+delta)*A(".5")+A(".179")/(4*A(".87")) < A(".87")/A("2.8")+A(".87")*delta/(A("1.4")*u)
    I = u*u/2+2*u*delta+A(".0013")**2+A("1e-27")
    print("Signed mixed integral", I)
    assert I < A(".14")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    shells()
    absorption()
    sorting()
    print("SCM1–SCM3 margins passed")
