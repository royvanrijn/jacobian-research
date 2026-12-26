"""Directed scalar margins for SRB1–SRB5. Run with python-flint."""
from flint import arb as A, ctx

ctx.prec = 200
pi = A.pi()
f = 1/(2*pi).sqrt()
g, a, b = map(A, ("1e-11", "310000", "510000"))
cap, s, last, n = map(A, (".0018", ".56", "22500", "1300"))
spacing = A(296000)


def phi(x):
    return f * (-A(x)**2/2).exp()


def radial():
    assert 4*f*A(-32).exp() < A("1e-12")
    assert 1-2*f*A(-32).exp()/8 > A(".999")
    assert A(".999")*(A(".04")*(a-20)-9)-8*f > 10000
    assert 4*f/10000 < A(".001")
    assert A(".04")*(a-20) > 48
    assert A("2.53")*(a-20)/(A(".04")*(a-20)-48) < 106
    K = A(3070)
    avg = K/(b-a)
    assert avg < A(".0154")
    J = (1+40/a)**2*(6*f+avg)
    D = (1+106/(a-20))*(A("2.001")*J-A("1.001")*(6*f-A("2e-12")))+A("1e-27")-6*f
    assert D < A(".034")
    assert 3*D.sqrt()+4*pi*b*A(-400).exp() < A(".554")
    print("Full radial excess below", D)


def pinning():
    assert 3*(A("1.5")-(-A(".431")**2/A("1.99")).exp())*A("1.001")/pi < A(".60")
    assert 2*A("15.8")*f + A(".005")*(pi/2).sqrt()+A(".61") < A("13.4")
    assert (A("15.51")*g*4*b).exp() < A("1.001")
    assert 2*g*b < A(".000011")
    assert 8*pi*(2*b)**2*(A(-200).exp()+A(130-512).exp()) < A("1e-50")
    d = A(".25")
    L = A("1.35")
    z = L*A(3).sqrt()
    assert pi*(z+d)/2*((z+d)*d).exp() < 24
    c = (-z*d-d*d/2).exp()
    assert c > A(".5") and 24*d*c/pi > 1
    M = ((pi/2).sqrt()*(A(2).sqrt()*L).erf()/8-L*(-2*L**2).exp()/4)/pi
    assert M > A(".046")
    assert 2*((2+L/last)**3/(3*M)).sqrt()+A(80).sqrt()/last < A("15.4")
    assert 2*(2+L/last)*24*L/(pi*M)+40 < 960
    z = A(3).sqrt()/2
    mass = ((1+z)/A(2).sqrt()).erf()-(z/A(2).sqrt()).erf()
    assert phi(".5")*mass > 1/A(9)
    assert 1/phi(".5") < 3 and 2*(z+2+2*f) < 8
    C = 2*sum(j**3*phi(j-1) for j in range(1, 21))
    assert 33*C < 271 and 150*C < 1240
    assert 20*18+4*72+1240 < 1900
    print("Lag moment", M)


def annulus():
    R = 36*b+1000
    assert g*R < A(".0004")
    assert (A("15.51")*g*R*(1+A(20)/2900)).exp()-1 < 16*g*R < A(".003")
    assert 4*pi*R**2*A(130-512).exp() < A("1e-100")
    assert 4*pi*R**2*A(-200).exp() < A("1e-40")
    assert (2*f*4*pi/3*(1+16*g*R)+A("1.6")*pi*g*R)/(1-16*g*R) < A("3.364")
    assert 16*2*A("3.364")+A("1.6")*pi < 120
    assert A("3.364")*A("2.4") < A("8.08")
    for q, bound in [(A(2900), "4.28"), (a, "4.22")]:
        assert (A("3.364")*(q+40)+A("1e-40"))/(2*f*q) < A(bound)
    assert 2*(3*A("8.08")+9*A("8.56"))/A(".15") < 1360
    assert 3000*2**13 > R and 9000+2*13*1360 < 58000
    for gamma, C in [(".01", 350), (".17", 26)]:
        assert A("1.001")*(f*(1+1/A(gamma))*A("8.08")+A("4.22")/4)*(1+100/a) < C

    def extra(q, T):
        return 80+(2*T+1+120*g*q*q)/(2*f)

    assert A("4.22")*36-36+58000/b < A("4.9")*(25-A(350)*36/35000)
    top = A("1.8")*b
    for q in [11*b, 36*b]:
        assert extra(q, 35000)/q < A(".04")
        assert A("3.69")*q-3*top+58000 < A("3.92")*(q-top-200-350*q/26000)
    assert extra(36*b, 26000)+58120 < A(".92")*(4*b-top-200-350*4*b/26000)
    assert extra(4*b+50, 26000)+58120 < A(".58")*(top-b-200-26*top/230-1360/A(".04"))
    assert g*(top+1000)*16 < A(".001")
    assert 6*f*187 < 450 and (1-187/(a-20))*A("1.002") > 1
    assert A("1.002")*(2*f*extra(top, 230)+1301+450*((b+20)/(a-20)).log()) < 3070
    deficit = (1300+2*f*60+5)/(2*f*a)+120*g*b/(2*f)
    assert 6*deficit < A(".3")**2 and 1+A(".3") < A(2).sqrt()
    z = A(".092")
    assert deficit < A(".75")*z*z
    assert 4*(1+20/a)/(1-20/a)/((1-20/a)**2-z*z).sqrt() < A("4.01")/(1-z*z).sqrt()
    I = (A(".554")+A("4.01")*f*z/(1-z*z).sqrt())**2/4
    print("Mixed integral below", I)
    assert I < A(".124")


def descent():
    R = A(".99")-A("13.4")*960*A("1.01")*g*b
    assert R > A(".92")
    assert A("13.4")*A("15.4")*A("1.01")**A("1.5") < 210
    assert (230-210/R)*g*last**A("1.5")*A("1e-8") > A("1e-48")
    for H in a, b:
        assert (A(".99")-A("13.4")*960*g*H)*cap**2 > A("13.4")*A("15.4")*g*H*cap+A(".502")/H
    assert A("4.04")*A(".124") < A(".502")
    D = A(".213")
    assert A(".224")-3240*cap**2 > D
    B = (A("3.03")/R).sqrt()*((40/D).sqrt()+(271/D).sqrt()+20+1900*cap/D)
    assert B < 160
    x = cap*s.sqrt()
    assert cap < n*g*a
    for H in a, b:
        assert x*x > 230*g*H*x+(160*cap)**2/H
    assert 230+160*cap/(g*a**A("1.5")) < n*s**A("1.5")
    for H in last, cap/(n*g):
        assert (33+35000*n*g*H)/H.sqrt() < A(".29")
    assert n**2*s**3 > 230*n*s**A("1.5")+(A(".29")*n)**2
    assert 230*g*s*b+A(".29")*cap < x
    end = last*s
    assert end > 8680 and last > 15500
    assert A(".016")*end > 130
    assert A(".032")*(500000/end+20)*(n*g*18750)**2+(20*A(".032")).sqrt()*n*g < A(".008")*A(".016")**2
    assert A(".032")*(A(500000)/18750+20)*cap**2+(20*A(".032")).sqrt()*n*g < A(".03")*A(".016")**2
    assert (A(".54")/3)**2 > A(".03")
    X = n*g*last**A("1.5")
    assert X**2 < A(".005")
    assert 8*g+5 < 6 and A(".331")-A("-12.5").exp() > A(".33")
    assert 2*f*A(14).sqrt()*X**2/(1-g*g/4)**A("1.5") < A(".015")
    assert A(".96")*a > spacing
    print("First recut coefficient and terminal root", B, X)


def density(x):
    return f*phi(x)


def contact():
    assert A(".6")*(10000*g+A("1e-55")/A("1.59e-12")) < A(".001")
    assert 3*f*(256*g).exp()/(1-10000*g*g-A("1e-55")) < A("1.21")
    assert 2*(147000+32) < spacing
    assert A(".99")*(6*f*147000-1301) > 347000
    eps = A(".005")*g+A("1.21")*A(".48")/347000
    P = 3*f/2
    D = 200*eps/11
    for prev, t, coeff, bound in [(14*D, "1.2", ".26", 72), (72*eps, "2.4", ".69", 28), (28*eps, "4", ".849", 23)]:
        t = A(t)
        assert t*(2*P*prev).sqrt() < A(".031")
        assert 2*P-14*D-1/(t-A(".07")*t*t) > A(coeff)
        assert 1+(200/A(11)+A(".002"))/A(coeff) < bound
    assert A(".12")*spacing > 16000
    assert spacing*g < A(".008")
    assert A("15.40")-A("4.5")*A(".008") > A("15.36")
    assert 20000*(-A("15.36")**2/2).exp()/(spacing*A("1.6e-12")) < A(".001")
    assert (-16*A("1.18")*A(".008")).exp() > A(".85")
    assert 2*33/(A(".85")*A(".021")) < 3700
    t = A(".00399")
    assert 2*t < A(".008") and t > 16000*g
    assert A(".9")*(A(3).sqrt()-1)*A(".20")*t**3*A("1.3e8") > 1
    debit = 3700/spacing+A("1.3e8")*g
    print("Feedback", 23*A("1.21")*debit)
    assert 23*A("1.21")*debit < A(".385")
    assert 23*(A(".005")+A("1.21")*A(".161")) < A("7.5")*A(".615")
    assert A(".001")+A("7.5")*debit < density(".1")
    Y = A("7.5")*g
    for radius, l, u, alpha, k in [(".004", ".93", "1.071", ".20", 17), (".04", ".78", "1.28", ".10", 6)]:
        t, l, u = map(A, (radius, l, u))
        assert (-k*t).exp() > l and (k*t+A(".00001")).exp() < u
        slope = (l*A("1.36")-A(".6")*t*u*pi.sqrt())/(6*u*A(".411"))
        assert (slope*(1-200*g/A(".00399")))**2 > A(alpha)
    assert A(".096")*A(".10")*A(".04")**2*density("4.55") > Y
    assert A(".05")*A(".13")*A(".03")**2*density("1.03") > Y
    assert A("2.5")*(A(3).sqrt()/2-A(".01"))-2 > A(".136")
    assert A("2.5")/(1-g*g/2)+2 < A("4.51")
    assert 16000*g < A(".000001")
    assert 2*Y/A(".14") < A(".13e-6") and density(".101") > A(".14")
    length = A(".000059")
    a1, a2 = A(0), A(0)
    for i in range(100):
        r = density(A(".101")+A(i+1)/100)
        a1 += 1/(100*r)
        a2 += (1-A(i)/100)**2/(100*r)
    assert a1 < A("8.01") and a2 < A("2.32")
    assert a2+(length+Y/density("1.101"))/density(".101") < A("2.33")
    assert (2*Y).sqrt()*(a1.sqrt()+A("2.33").sqrt()) < length
    assert 2*A(".0000605")/A(3).sqrt() < A(".00007")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    radial()
    pinning()
    annulus()
    descent()
    contact()
    print("SRB1–SRB5 margins passed")
