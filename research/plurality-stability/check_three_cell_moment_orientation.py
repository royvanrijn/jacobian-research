"""Directed margins for MO1–MO4. Use python-flint with assertions enabled."""
from flint import arb as A, ctx

ctx.prec = 200
pi = A.pi()
f = 1/(2*pi).sqrt()
g, a, b = map(A, ("6e-13", "1.9e6", "3.15e6"))
s, cap, first, last = map(A, (".56", ".0018", ".00165", "50000"))


def phi(x):
    return f * (-A(x)**2/2).exp()


def orientation():
    c=A("1.59")
    assert c < 4*f and 8*f**2 > 1
    assert (1-A(7)/24)/pi.sqrt() > A(".399")
    assert f+c/4 < 2*A(".399")
    assert f+c*phi(1) < A(".8")
    assert 2*phi(1)+c*f < A("1.2")
    assert A("5.2")*(A(2).erf()-A(".5").erf())/2 > A("1.2")
    assert A(".8")/(4*A(".399"))+A("5.2")/4 < 2
    assert 2*A(".015")+ (5+1/A(5)+c)*A("-12.5").exp() < A(".0301")
    err=A(".0301")
    assert c*A(".75")*A(".33")*A(".67")-2*err > A(".202")
    assert A(".202")-c*err*f>0
    assert A(".202")/(A(3).sqrt()/2)>f/2
    assert (2*A(".202")-A("1.5")*err)/(A(3).sqrt()/2)>f
    assert 2*A(14).sqrt()*f*A(".005") < A(".015")
    assert 3*2*A(14).sqrt()*f < 600*A(".015")
    print("Directional inequalities and inversion thresholds passed")


def annulus():
    R=27*b+1000
    assert g*R < A(".0004")
    assert (A("15.51")*g*R*(1+A(20)/2900)).exp()-1 < 16*g*R < A(".001")
    assert 4*pi*R**2*A(130-512).exp() < A("1e-100")
    assert 4*pi*R**2*A(-200).exp() < A("1e-40")
    assert (2*f*4*pi/3*(1+16*g*R)+A("1.6")*pi*g*R)/(1-16*g*R) < A("3.352")
    assert A("4.21")*27-27+58000/b < A("4.9")*(18-A(350)*27/40000)

    def extra(q,T):
        return 80+(2*T+1+120*g*q*q)/(2*f)

    for q in [9*b,27*b]:
        assert extra(q,40000)/q < A(".014")
    assert A("3.664")-A(3)*A("1.8")/9+58000/(9*b) < A("3.92")*(1-A("1.8")/9-200/(9*b)-A(350)/30000)
    assert A("1.001")*(f*5*A("8.05")+A("4.21")/4)*(1+100/a)<18
    top=A("1.8")*b
    assert extra(27*b,30000)+58120 < A(".4")*(A(".8")*b-20200-18*top/400-1350/A(".04"))
    assert 6*f*(3020+187*(top/3000).log())+1 < 11000
    pad=A(20000)
    L=b-a+2*pad
    r=a-pad
    assert (1+106/r)/(1-80/r)<A("1.0009")
    K=A(14300)
    assert A("1.001")*(2*f*extra(top,400)+11000) < K
    assert 3*(L/K).sqrt()/2>11
    assert (pi/2)*(L/(2*r)+4*(b+pad+20)/pad)<2000
    free=b-a-40-K/A(".24")
    C=2*(A("1.001")*3*(L*K).sqrt()+2001)/free
    print("Two-sided mismatch below",C)
    assert C < A(".70")
    assert 6*((11000+2*f*60+5)/(2*f*a)+120*g*b/(2*f)) < A(".216")**2
    z=A(".432")
    for _ in range(7):
        z=A(".144")+z*z
    assert z < A(".18")
    assert (A(".70")+9*f*A(".18")/(1-A(".18")**2).sqrt())**2/4 < A(".47")


def descent():
    q=A(".25")
    k=A(".23")
    ratio=(-A(3).sqrt()*q-q*q/2).exp()
    assert ratio>A(".62")
    k0=ratio*(-q*q/2).exp()/pi
    assert k0 > A(".19")
    assert (1-(k0/k).sqrt()) < 150*k0*A(-2).exp()*A(".1")
    assert 150*q*ratio*A(-2).exp()/pi > 1
    assert (ratio*q*q/(2*pi*k)).sqrt() > q/2
    assert 2*((2+1/last)**3/(3*A(".0265"))).sqrt()+A(80).sqrt()/last < A("20.2")
    assert 2*(2+1/last)*405+40 < 1700
    assert (A("15.51")*g*4*b).exp()<A("1.001")
    assert 2*g*b < A(".00001")
    assert 8*pi*(2*b)**2*(A(-200).exp()+A(130-512).exp())<A("1e-50")
    R=A(".99")-A("27.5")*1700*A("1.01")*g*b
    assert R>A(".90")
    assert A("27.5")*A("20.2")*A("1.01")**A("1.5")<565
    assert 565/R<628
    for H in a,b:
        assert (A(".99")-A("27.5")*1700*g*H)*first**2>A("27.5")*A("20.2")*g*H*first+A("1.90")/H
    D=A(".215")
    assert A(".224")-3240*first**2>D
    B=(A("3.03")/R).sqrt()*((40/D).sqrt()+(271/D).sqrt()+20+13520*first/D)
    print("First cut coefficient",B)
    assert B<327
    x=cap*s.sqrt()
    n=A(4000)
    assert first<n*g*a
    for H in a,b:
        assert x*x>628*g*H*x+(327*first)**2/H
    assert 628+327*first/(g*a**A("1.5")) < n*s**A("1.5")
    for H in last,cap/(n*g):
        assert (33+35000*n*g*H)/H.sqrt() < A(".20")
    assert 628+A(".20")*n < n*s**A("1.5")
    assert 628*g*s*b+A(".20")*cap < x
    assert A(".032")*(500000/(s*last)+240)*(n*g*187500)**2+(160000*A(".032")).sqrt()*n*g < A(".008")*A(".016")**2
    assert s*last>15500
    X=n*g*last**A("1.5")
    print("Terminal root energy",X)
    assert X < A(".027") and X**2<A(".005")
    assert 8*g+5<6 and A(".331")-A("-12.5").exp()>A(".33")
    assert 2*f*A(14).sqrt()*X**2/(1-g*g/4)**A("1.5") < A(".015")
    assert (628-565/R)*g*last**A("1.5")*A("1e-8")>A("1e-48")
    assert A(".96")*a>A("1.82e6")


def contact():
    assert A(".6")*(10000*g+A("1e-55")/A("1.99e-13"))<A(".001")
    assert 3*f*(256*g).exp()/(1-10000*g*g-A("1e-55"))<A("1.21")
    assert A(".99")*(6*f*905000-11001)>A("2.12e6")
    eps=A(".005")*g+A("1.21")*A(".48")/A("2.12e6")
    P=3*f/2
    D=200*eps/11
    assert 3*(2*P*14*D).sqrt()<A(".031")
    assert 2*P-14*D-1/A("2.37")>A(".77")
    assert 1+(200/A(11)+A(".002"))/A(".77")<25
    assert 4*(2*P*25*eps).sqrt()<A(".031")
    debit=A(42000)/A("1.82e6")+A("7e9")*g
    print("Contact feedback",23*A("1.21")*debit)
    assert 23*A("1.21")*debit < A(".76")
    assert 23*(A(".005")+A("1.21")*A(".161"))<20*A(".24")
    Y=20*g
    assert A(".05")*A(".13")*A(".03")**2*phi("4.58")*f>Y
    assert A("2.5")*(A(3).sqrt()/2-A(".01"))-2>A(".08")
    assert A("2.5")/(1-g*g/2)+2<A("4.55")
    assert phi(".30")*f*A(".044")**2*A("1.82e6")/A(".921")**3>20
    assert A(".42")*A("1.82e6")>16000 and A(".42")*A(".00014")<A(".002")
    assert A(".25")*A(".42")**2>A(".044")
    t=A(".000001")
    assert t>16000*g
    assert A(".26")*t/2 > 2*Y/A(".14")
    assert f*phi(".101")>A(".14")
    length=A(".000039")
    S=A(".34")
    rho=phi(A(".101")+S)*f
    per=S+length+Y/rho
    cost=(2*per*Y/rho).sqrt()+Y/(S*A(".000020")*rho)
    print("Transported length cost",cost)
    assert cost < length
    assert A(".0000605")-t-length>A(".000020")
    assert 2*A(".0000605")/A(3).sqrt()<A(".00007")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    orientation()
    annulus()
    descent()
    contact()
