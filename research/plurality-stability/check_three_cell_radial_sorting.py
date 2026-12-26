"""Directed scalar checks for RSO1–RSO4. Run with python-flint and assertions."""
from flint import arb as A, ctx

ctx.prec = 200
pi = A.pi()
f = 1/(2*pi).sqrt()
g, a, b = map(A, ("2e-13", "3.1e6", "4.8e6"))
cap, shrink, base = map(A, (".0018", ".56", 6200))
end = shrink*base


def phi(x):
    return f * (-A(x)**2/2).exp()


def sorting():
    assert 2*phi(0) > A(".79")
    assert 1/f/2 < A("1.26")
    assert 2*A("1.26") < A("2.53")
    assert 6*phi(12) < A("1e-30")
    t=A(".45")
    assert f*(1-7*t*t/12) > A(".35")
    assert 4*A(".35")*t*t > A(".24")
    assert A(".3")*(1-f*A(".3")) > A(".24")
    assert 1-f*A(".3") > A(".87")
    assert 1/A(".35").sqrt() < A("1.7")
    assert 2*A(".24").sqrt()/A(".87") < A("1.7")
    assert A("1.7")*A(3).sqrt() < 3
    assert 1+6*f/A(".24") < 11
    # Lower bound on the angular masses by the outward half of the same-label flux.
    assert 1-2*A(1).exp()*A(-400).exp() > A(".99999")
    assert (A("15.51")*g*(27*b+1000)).exp() < A("1.001")
    assert (A(".5")*pi.sqrt()*A(".5").exp()) < 3
    assert A(2).exp()/(2*A(2).sqrt()) < 3
    tail = phi(2)-(1-A(2).sqrt().erf())
    assert tail < A(".009")
    assert A("1.001")*(3*A(".04")+2*pi*(1+A(20)/3000)*A(".009"))+A(".001") < A(".19")
    R=27*b+1000
    assert 2*pi*R*A(130-200).exp() < A(".001")
    assert A("2.53")/(A(".04")-A(48)/3000) < 106
    print("Inversion, circle and radial mass estimates checked")


def annulus():
    R=27*b+1000
    assert g*R < A(".0004")
    assert (A("15.51")*g*R*(1+A(20)/2900)).exp()-1 < 16*g*R
    assert 4*pi*R**2*A(130-512).exp() < A("1e-100")
    assert 4*pi*R**2*A(-200).exp() < A("1e-40")
    assert (2*f*4*pi/3*(1+16*g*R)+A("1.6")*pi*g*R)/(1-16*g*R) < A("3.352")
    loss=A(58000)
    assert 3000*2**18 > 27*b
    assert A("4.21")*27-27+loss/b < A("4.9")*(18-A(350)*27/40000)

    def extra(q,T):
        return 80+(2*T+1)/(2*f)+120*g*q*q/(2*f)

    for q in [9*b,27*b]:
        assert extra(q,40000)/q < A(".014")
    assert A("3.664")-A("3")*A("1.8")/9+loss/(9*b) < A("3.92")*(1-A("1.8")/9-200/(9*b)-A(350)/30000)
    assert A("1.001")*(f*5*A("8.05")+A("4.21")/4)*(1+100/a)<18
    assert extra(27*b,30000)+loss+120 < A(".4")*(A(".8")*b-20200-18*A("1.8")*b/400-1350/A(".04"))
    assert A(".5")-A(".08") > A(".4")
    top=A("1.8")*b
    debit=6*f*(3000+187*(top/3000).log())+1
    print("Integrated baseline loss below",debit)
    assert debit < 11000
    assert 2*f*extra(top,400)+11000 < 14000
    assert 6*f*(3000+20+187*(top/3000).log())+1 < 11000
    assert A(1)-A(20).erf() < A("1e-100")
    # Change from narrow to full radial Gaussian
    pad=A(20000)
    L=b-a+2*pad
    r=a-pad
    scale=(1+106/r)/(1-80/r)
    assert scale < A("1.001")
    k=A("1.001")*14000
    M=3*(L*k).sqrt()+11*k
    assert (pi/2)*(L/(2*r)+4*(b+pad+20)/pad)<2000
    assert (1+20/r)<A("1.001")
    assert 2*pi*(b+pad+20)*L*A(-400).exp() < A("1e-40")
    free=b-a-40-k/A(".24")
    B=2*(A("1.001")*M+2001)/free
    print("Two-sided mismatch below",B)
    assert B < A(".81")
    shortage=(11000+2*f*60+5)/(2*f*a)+120*g*b/(2*f)
    assert 6*shortage < A(".18")**2
    z=A(".36")
    for _ in range(4):
        z = A(".12")+z**2
    assert z < A(".16")
    assert (A(".81")+9*f*A(".16")/(1-A(".16")**2).sqrt())**2/4 < A(".5")
    print("Mixed integral below 1/2")


def induction():
    # WT2, unchanged except for the first cut and the last scale.
    assert (A("15.51")*g*4*b).exp() < A("1.001")
    assert 2*b*g < A(".00001")
    assert 8*pi*(2*b)**2*(A(-200).exp()+A(130-512).exp()) < A("1e-50")
    start=A(".00122")
    for H in [a,b]:
        assert (A(".99")-A("27.5")*8800*g*H)*start**2 > (
            A("27.5")*A("20.2")*g*H*start+A("2.03")/H)
    assert A(".225")-A(".001")-81*300*start**2>A(".187")
    assert A(".99")-A("27.5")*8800*A("1.01")*g*b > A(".75")
    k=(A("3.03")/A(".75")).sqrt()
    D=A(".187")
    assert k*((208/D).sqrt()+41700*start/D+(271/D).sqrt()+20)<750
    for d,B in [(".14",33),(".22",28)]:
        D=A(d)
        assert k*((6/D).sqrt()+(A("4.14")/D).sqrt()+A("4.2")) < B
        assert k*2400/D < 35000

    def coeff(H):
        return 565/(A(".99")-A("27.5")*8800*A("1.01")*g*H)

    n=A(6000)
    assert coeff(b)<754
    assert start < n*g*a
    for H in [a,b]:
        assert 754*g*H+750*start/H.sqrt() < cap*shrink.sqrt()
    assert 754+750*start/(g*a**A("1.5")) < n*shrink**A("1.5")
    # Large scales only. Treat the last six steps separately.
    assert base/shrink**6 < a
    assert base/shrink**6 > 100000
    assert 33/A(100000).sqrt()+35000*n*g*A(100000).sqrt() < A(".28")
    assert (33+35000*cap)/(cap/(n*g)).sqrt() < A(".28")
    assert 754+A(".28")*n < n*shrink**A("1.5")
    assert 754*g*b+A(".28")*cap < cap*shrink.sqrt()
    for i in range(6,0,-1):
        H=base/shrink**i
        assert H < a and n*g*H < A(".0003")
        n=(coeff(H)+(28+35000*n*g*H)*n/(shrink*H).sqrt())/shrink**A("1.5")
        print('Terminal N',i,n)
        assert n < 6000
    X=n*g*base**A("1.5")
    print('Terminal X',X)
    assert X < A(".00038")
    assert (1-A(7)/24)/pi.sqrt() > A(".39")
    assert 2*A(14).sqrt()/A(".39") < 20
    B=(2*(A("10.5")*4*33).sqrt()*X+5920*X**2)*(1+f)+(40*f).sqrt()*X+180*f*X**2
    print('Mismatch',B)
    assert f*B+A(".00001") < A(".024")
    assert 4*A("-.5").exp()*f*B+A(".0001") < A(".057")
    assert 1000*g < A("1e-9")
    assert A(".96")*a > A("2.95e6")
    # Geometry and density on the smaller disks
    assert 2*((2+1/base)**3/(3*A(".0265"))).sqrt()+A(640000).sqrt()/base < A("20.2")
    assert 2*(2+1/base)*2000+480 < 8800
    t,rad=A("2e-6"),A(".016")
    assert rad*end>55
    assert (A(".993")*A(".84")-A(".6")*A("1.007")*A(".0004")*pi.sqrt())/(3*A("1.007")*A("1.35"))>A(".20")
    assert (A(".20")*(1-A(4)/55)/2)**2>A(".008")
    assert (4*A("2.05")/A(".0265")).sqrt()*cap+2000*cap**2+(146*t/end).sqrt()+1700*t+rad < A(".0585")
    assert 2*rad*(1/t/end+240)*(6000*g*187500)**2+(160000*2*rad).sqrt()*6000*g < A(".008")*rad**2
    assert A(".912")+A(".068")+20/base<A(".984")
    assert (A(".912")-20/base)**2-A(".86")**2>A(".29")**2
    assert A(".635")-23/base>A(".63")
    assert (A("1.415")/A(".178")).sqrt()+27*cap+A(44000).sqrt()/base+44000*cap/base < A("3.2")
    assert (A("3.05")/A(".0265")).sqrt()+2000*cap+(A(146000)).sqrt()/base+1700000*cap/base < 15


def contact():
    assert A(".6")*(10000*g+A("1e-55")/A("4.9e-14")) < A(".001")
    assert 3*f*(256*g).exp()/(1-10000*g*g-A("1e-55")) < A("1.21")
    assert A(".99")*(6*f*A("1.47e6")-11000-1)>A("3.45e6")
    w=A(".48")/A("3.45e6")
    eps=A(".005")*g+A("1.21")*w
    deficit=200*eps/11
    P=3*f/2
    assert 4*(2*P*14*deficit).sqrt() < A(".031")
    assert 2*P-14*deficit-1/A("2.88") > A(".849")
    assert 1+(200/A(11)+A(".002"))/A(".849") < 23
    t=A(".00098")
    assert A(".90")*A(".25")*(A(3).sqrt()*t-t)*t*t*A("7e9") > 1
    debit=A(42000)/A("2.95e6")+A("7e9")*g
    print("Contact feedback",23*A("1.21")*debit)
    assert 23*A("1.21")*debit < A(".44")
    assert 23*(A(".005")+A("1.21")*A(".161")) < A("8.3")*A(".56")
    assert A("8.3")*debit+A(".001") < A(".14")
    Y=A("8.3")*g
    assert phi(".1")*f > A(".14")
    k=(A(".83")*A("1.36")-A(".6")*A("1.2")*A(".03")*pi.sqrt())/(3*A("1.2")*A(".411"))
    assert A("-.18").exp() > A(".83") and A(".18").exp() < A("1.2")
    assert (k*A(".999")/2)**2>A(".13")
    assert A(".05")*A(".13")*A(".03")**2*phi("5.03")*f > Y
    assert A(".08") < A(".1")*A(3).sqrt()/2
    assert A("2.65")*A(3).sqrt()/2-A("2.2") > A(".08")
    t,s,d=map(A,(".000042",".34",".0000605"))
    rho=phi(A(".1")+s+t)*f
    P=s+2*pi*t/A(3).sqrt()+Y/rho
    strip=(2*P*Y/rho).sqrt()+Y/(rho*s*(d-t))
    print("Local strip cost",strip)
    assert strip < A(".26")*t/2
    assert 2*d/A(3).sqrt() < A(".00007")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    sorting()
    annulus()
    induction()
    contact()
