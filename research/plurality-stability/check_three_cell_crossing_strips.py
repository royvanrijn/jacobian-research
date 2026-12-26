"""Directed scalar margins in CSX1–CSX4. Requires python-flint."""
from flint import arb as A, ctx

ctx.prec = 200
pi = A.pi()
f = 1/(2*pi).sqrt()
g, a, b = map(A, ("1.6e-12", "700000", "1150000"))
s, cap, first, last = map(A, (".56", ".0018", ".00165", "40000"))
spacing = A(665000)


def density(x):
    return f**2 * (-A(x)**2/2).exp()


def strips():
    assert 2*f/pi.sqrt()*A(".033") < A(".015")
    assert (A(3).sqrt()-1)/(2*A(2).sqrt()) > A(".24")
    assert A(".5")+A(2).sqrt()*A(".12") < A(".68")
    assert A(2).sqrt()*A(".125")*A(".12") > A(".021")


def radial():
    l, u = A(".993"), A("1.007")
    assert A(".008")*200**2 > 100
    c = (l*A("1.36")-A(".6")*A(".0004")*u*pi.sqrt())/3
    assert c/(2*u*A(".411")) > A(".54")
    assert c*A(".54")*A(".6") > A(".144")
    assert pi*3000*A(-70).exp() < A(".001")
    assert A(".001")+A("1.001")*A("1.04")*(3*A(".026")+2*pi*A(".009")) < A(".144")
    assert A(".04")*3000/3020 > A(".026")
    assert 26*500 == 13*1000
    assert A(-400).exp() < A("1e-170")
    assert A(".96")*9 > 8
    assert A(".96")*(1-2*f*A(-32).exp()/8) > A(".95")
    assert A(".95")*(13-9) > 8*f
    assert 4*f*A(-32).exp() < A("1e-12")
    assert 6*f*520+2*A("1e-12")*2*b < 1300


def annulus():
    R = 27*b+1000
    assert g*R < A(".0004")
    assert (A("15.51")*g*R*(1+A(20)/2900)).exp()-1 < 16*g*R < A(".001")
    assert 4*pi*R**2*A(130-512).exp() < A("1e-100")
    assert 4*pi*R**2*A(-200).exp() < A("1e-40")
    assert (2*f*4*pi/3*(1+16*g*R)+A("1.6")*pi*g*R)/(1-16*g*R) < A("3.352")
    assert A("4.21")*27-27+58000/b < A("4.9")*(18-A(350)*27/40000)

    def extra(q, T):
        return 80+(2*T+1+120*g*q*q)/(2*f)

    for q in [9*b, 27*b]:
        assert extra(q, 40000)/q < A(".014")
        assert A("3.664")*q-3*A("1.8")*b+58000 < A("3.92")*(q-A("1.8")*b-200-350*q/30000)
    assert A("1.001")*(f*11*A("8.05")+A("4.21")/4)*(1+100/a) < 45
    top = A("1.8")*b
    assert extra(27*b, 30000)+58120 < A(".72")*(A(".8")*b-20200-45*top/500-1350/A(".04"))
    pad = A(20000)
    length = b-a+2*pad
    r = a-pad
    assert (1+106/r)/(1-80/r) < A("1.0009")
    K = A(3450)
    assert 6*f*187 < 450
    assert A("1.001")*(2*f*extra(top, 500)+1301+450*((b+pad)/r).log()) < K
    assert 3*(length/K).sqrt()/2 > 11
    assert (pi/2)*(length/(2*r)+4*(b+pad+20)/pad) < 999
    free = b-a-40-K/A(".24")
    C = 2*(A("1.001")*3*(length*K).sqrt()+1000)/free
    assert C < A(".573")
    assert 6*((1300+2*f*60+5)/(2*f*a)+120*g*b/(2*f)) < A(".128")**2
    z = A(".256")
    for _ in range(8):
        z = A(".128")/A("1.5")+z*z
    assert z < A(".095")
    I = (A(".573")+9*f*A(".095")/(1-A(".095")**2).sqrt())**2/4
    print("Mismatch and mixed integral below", C, I)
    assert I < A(".212")


def descent():
    assert 2*((2+1/last)**3/(3*A(".0265"))).sqrt()+A(80).sqrt()/last < A("20.2")
    assert 2*(2+1/last)*405+40 < 1700
    assert (A("15.51")*g*4*b).exp() < A("1.001")
    assert 2*g*b < A(".00001")
    assert 8*pi*(2*b)**2*(A(-200).exp()+A(130-512).exp()) < A("1e-50")
    R = A(".99")-A("27.5")*1700*A("1.01")*g*b
    assert R > A(".90")
    assert A("27.5")*A("20.2")*A("1.01")**A("1.5") < 565
    assert (628-565/R)*g*last**A("1.5")*A("1e-8") > A("1e-48")
    for H in a, b:
        assert (A(".99")-A("27.5")*1700*g*H)*first**2 > A("27.5")*A("20.2")*g*H*first+A(".857")/H
    assert A("4.04")*A(".212") < A(".857")
    D = A(".215")
    assert A(".224")-3240*first**2 > D
    B = (A("3.03")/R).sqrt()*((40/D).sqrt()+(271/D).sqrt()+20+13520*first/D)
    assert B < 327
    x = cap*s.sqrt()
    n = A(3200)
    assert first < n*g*a
    for H in a, b:
        assert x*x > 628*g*H*x+(327*first)**2/H
    assert 628+327*first/(g*a**A("1.5")) < n*s**A("1.5")
    for H in last, cap/(n*g):
        assert (33+35000*n*g*H)/H.sqrt() < A(".21")
    assert 628+A(".21")*n < n*s**A("1.5")
    assert 628*g*s*b+A(".21")*cap < x
    assert A(".032")*(500000/(s*last)+20)*(n*g*187500)**2+(20*A(".032")).sqrt()*n*g < A(".008")*A(".016")**2
    assert s*last > 15500
    X = n*g*last**A("1.5")
    print("Terminal root energy", X)
    assert X**2 < A(".005")
    assert 8*g+5 < 6 and A(".331")-A("-12.5").exp() > A(".33")
    assert 2*f*A(14).sqrt()*X**2/(1-g*g/4)**A("1.5") < A(".015")
    assert A(".96")*a > spacing


def contact():
    assert A(".6")*(10000*g+A("1e-55")/A("5.99e-13")) < A(".001")
    assert 3*f*(256*g).exp()/(1-10000*g*g-A("1e-55")) < A("1.21")
    assert 2*(329000+32) < spacing
    assert A(".99")*(6*f*329000-1301) > 775000
    eps = A(".005")*g+A("1.21")*A(".48")/775000
    P = 3*f/2
    D = 200*eps/11
    assert A("1.6")*(2*P*14*D).sqrt() < A(".031")
    assert 2*P-14*D-1/(A("1.6")-A(".07")*A("1.6")**2) > A(".49")
    assert 1+(200/A(11)+A(".002"))/A(".49") < 40
    assert 4*(2*P*40*eps).sqrt() < A(".031")
    assert 2*P-14*D-1/A("2.88") > A(".849")
    assert 1+(200/A(11)+A(".002"))/A(".849") < 23
    assert A(".12")*spacing > 16000
    assert spacing*g < A(".004")
    assert A("15.40")-A("4.5")*A(".004") > A("15.38")
    assert 20000*(-A("15.38")**2/2).exp()/(spacing*A("6e-13")) < A(".001")
    assert (-16*A("1.18")*A(".004")).exp() > A(".92")
    assert (1+4*A("1.18"))**2 < 33
    assert 2*33/(A(".92")*A(".021")) < 3500
    t = A(".00199")
    assert 2*t < A(".004") and t > 16000*g
    assert A(".9")*(A(3).sqrt()-1)*A(".25")*t**3*A("8e8") > 1
    debit = 3500/spacing+A("8e8")*g
    print("Contact feedback", 23*A("1.21")*debit)
    assert 23*A("1.21")*debit < A(".19")
    assert 23*(A(".005")+A("1.21")*A(".161")) < 6*A(".81")
    assert A(".001")+6*debit < A(".041") < density(1)
    assert A(".05")*A(".13")*A(".03")**2*density("4.58") > 6*g
    assert A("2.5")*(A(3).sqrt()/2-A(".01"))-2 > A(".08")
    assert A("2.5")/(1-g*g/2)+2 < A("4.55")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    strips()
    radial()
    annulus()
    descent()
    contact()
    print("CSX1–CSX4 margins passed")
