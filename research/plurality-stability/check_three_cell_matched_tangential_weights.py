"""Directed margins for the unrestricted near-one comparison using binary normals."""
from flint import arb as A, ctx

ctx.prec = 180
pi = A.pi()
f = 1/(2*pi).sqrt()
e = A("1e-49")
R = A("1e19")
U = A(".08")*R
spacing = 10**17*e
b = A("2e-22")


def matched():
    eps = A("1e-9")
    assert 4/A(3)+(2+4*eps)*eps.exp()-2 < A("1.34")
    assert 8/A(1).exp() < 3 and 18/pi.sqrt() < A("10.5")
    t = (pi/2).sqrt()
    assert t < A("1.3") and 7*t < 9 and 1+3*t/8+A(".5")+t/4 < A("2.4")
    C = A("1.2e7")
    radial = A("4.02")+A("1.1e8")*A("1.34")+A("4.1")*(1/A(2)+(A("2.6")+A("10.5")/4+A("4.8"))*C)
    assert radial*eps < A(".65")
    assert A(".35")-A("11.25")*C*eps > A(".2") > A("1.6e-8")*C
    assert A(".2")-6*C*eps > A(".12")
    assert (A("1.1")+A("4.2")/A(1).exp())*A(".005").exp() < 4
    assert 9000*A(".34") > 3000 and 4*A(".34") > 1
    r = A(".892")
    assert A("4e-5")**2/(1+r) < eps
    assert 3 < 3000*A(".3")*2*f*f*(-A("2.3")**2/2-A("1.5")).exp()
    assert 12*f < 5 and 18*A("1e-5")*3000 < A(".541")
    assert eps < A(".14")**2*A("1e-5")
    assert 3*f/2-A(".14")*A(2).sqrt() > A(".39")
    assert 8*A(".14")/pi < 2*r**3*A(".39")*A(".99")
    print("Relative midpoint loss at the endpoint", radial*eps)


def translated():
    R = A("4e-5")
    assert f*A("-.5").exp()*A(3).sqrt()/4 > A(".1")
    assert 10/(2*pi) < A("1.6")
    assert 3/pi < (1-A(".216")/4).sqrt()
    assert 16*A("1.1")*A("1.6")+A("1.6")**2/A(".15") < 50
    assert 4*A("1.1")*5*R**3 < A(".001")
    assert A("4e8")*A("2e-9")**A("1.5") < A(".001")
    assert 1200*A("2e-5")*R*3000 < A(".004")
    assert 1200*A(".216")*R < A(".011")
    assert A(".216")/(2*A("1.892")) < A(".06")
    assert 2*A(".39")*A(".99")/A("1.06")**A("1.5") > A(".68")
    assert R**2 < A(".01")**2*A("1.892e-5")


def fitting():
    # Physical winner disks up to radius 6e-6.
    assert (-A(".0007")).exp() > A(".999")
    assert A(".0007").exp() < A("1.001")
    assert 102*A("6e-6") < A(".0007")
    assert 102*A("3e-6") < A("1.01").log()
    assert A(".331")-A("-4.5").exp() > A(".16")
    k = lambda d: (A(".999")*A(d)-A(".6")*A("6.006e-6")*pi.sqrt())/(3*A("1.001")*A(".411"))
    assert k(".84")*100 > 20
    assert (k("1.36")*(1-A(300)/16000)/2)**2 > A(".26")
    for scale, delta, lam, m in (
        (2*b, A(1)/(2*10**17), A("3.3e-13"), A(".2")),
        (2*R*e, 1/(2*R), A("3e-15"), A(".02")),
    ):
        K, w = 305, 20*delta
        assert scale*K*102 < A("1e-12")
        assert (101*pi+67*101)*K*K*scale < lam
        assert 4*pi*K*K/delta*A(-200).exp() < lam
        assert 16000*delta < m and m*scale < A("1e-7")
        assert A("1.16")*(A("200.5")*10*delta+10*w)*A("1.0001") < A(".045")*lam
        assert (4*pi/3*(300+2*w)+4*lam)/260+A(".045") < A("4.9")
        assert (A("3.65")*40+100*lam)/(38-2*w)+A(".045") < A("3.92")
        assert 6*(1+w)*w/A(".01") < lam
        assert 4*30800*K*200*lam < (m*A(".26"))**2
        # Mean shift on every mesh interval and residual bad fibers.
        J = 200*lam
        mean = (A(90).sqrt()+A(33).sqrt())*12*(610*J).sqrt()+16*(90+20)*J
        print("Disk, mean shift", m, mean)
        assert mean < m/3
        # Last edge into a fiber and the two absolute sorting errors.
        assert 2*(A(246)*A(".00002")).sqrt()+4*110*m*A(".00002") < 1/A(6)
        bad = J/(A(".00002")*m**2)
        assert m*bad+2*((90000*m*J*delta).sqrt()+m*90000*J) < A(".26")*(m/2)**2
    assert 4*(A(".4")+6/(A(10)**17)) < A(3).sqrt()


def packing():
    assert 14*200/A(11)+1 < 257
    assert 2*46*257*A(".921")**3/(A(".99")*A(".045"))**2 < A("1e7")
    assert A(".26")*A(".42")**2 > A(".045")+600*e/b
    assert A(".84")+12*e/b < A(3).sqrt()/2
    assert A(".92")+6*e/b < A(".921")
    assert (1+4*A("1.421"))**2 < 46
    assert A("-.0004").exp() > A(".99")
    assert A(".26e-16")*A("1e-7")/2*A("2e26") > 257
    assert A("2e26")*b+A("1e7") < A("1.05e7")
    coef = A("1.05e7")/b
    feedback = 400*spacing*coef
    assert feedback < A(".211")
    assert 700*e/spacing+400*A(".16") < 90*(1-feedback)
    assert 90*spacing*coef < A(".061")
    loss = 257*100*spacing
    assert 4*loss.sqrt() < A("1e-8")
    assert A(".0009")*A("1e-10")*A("9e-14")*A(".26") > loss
    assert 1340 < 1800*(1-feedback) and 257*1800 < 5*10**5
    print("Feedback", feedback)


def binary():
    assert 2*pi*f*A(".0001").exp()/A(".999") < A("2.52")
    assert A("2.52")*A("1.001").exp() < 7
    assert pi*(A(".49")-2*A(".401")/3) > A(".69")
    assert 7*A("4.1")/A(".69") < 45
    assert A("1.01")*A("4.01")**2*A("2.52")/(2*pi*A(1).exp()) < A("2.5")
    E = A("3.3e-16")
    assert 2*A("1.03")**2*45*A("2.5")/U+A("1e-50") < E
    assert E*pi*A("21.125").exp() < A(".0015")**2
    assert A("4.5")**2*A(".003") < A(".014")*(A("4.5")-A(".0015"))
    assert 2*(A("2.249")/A(2).sqrt()).erfc()+A(".17")*A(".014") < A(".054")
    assert (A(".2")/A(2).sqrt()).erfc()/2 < A(".49")-A(".054")
    assert 2*A(".999")*f*A("-.02").exp()-2*A(".054").sqrt() > A(".3")
    for radius,den in [(1,12),(2,50),(6,500000000)]:
        assert A(".99")*(-A(radius)**2/2).exp()*den > 2*pi
    d = A(".00003")
    assert d**3/6 > 12*E
    assert 2*d+(500000000*E).sqrt() < A(".04")
    for length, bound in [(41000, ".008"), (14, ".000076")]:
        assert 2*d+((length+1)*50*E).sqrt()+(50*E).sqrt() < A(bound)
    print("Binary normal energy", E)


def transport():
    H = 128
    err = 10**6*(2*(e*R+100*(e*R)**2)+100*e*R+R*A(-256).exp())
    assert err < A("1.1e-22") and A(".0043")*2*f > A(".00323")
    for frac, slope, coeff, limit in (
        (".02", ".009", "5e-20", "1e-8"),
        (".005", "2e-8", "5e-25", "1e-13"),
        (".002", "2e-13", "2e-29", "4e-18"),
        (".001", "8e-18", "1e-33", "3e-22"),
        (".001", "6e-22", "7e-38", None),
    ):
        a = A(coeff)
        assert A(slope)/(1+A(frac)*R-3*H)+3*A("1e-50")/A(".39") < a
        if limit:
            assert 2*(100*230*a*H**3+A("1e-40"))+err+A("1e-28") < 2*f*A(limit)
        else:
            assert 46*a*(3*H+(3*H)**2//4) < A("2e-31")
    assert 10**4*e*R+10**8*R*A(-5000).exp() < A("2e-26")
    assert 2*e*R+20*A("2e-31")+150*e+A("1e-100") < A("1e-29")
    assert 70*A("2e-31")+510*e+A("1e-100") < A("2e-29")
    assert 3*A("1.2e-24") < A("4e-24")
    assert (A("1.2e-24")+3*A("1.001")*A("4e-24"))/2 < A("7e-24")
    assert 3*(120*A("1.5e-23")+A("2e-31"))/A(".8") < A("1e-20")
    assert 200*A("1e-20") < A("3e-18")
    I, Q = A("1e-34"), 2*R
    assert A("3e-18")**2+pi*(A("1.001")*R)**2*A(-5000).exp() < I
    assert (e*Q)**2 < A("1e-9")
    assert A(".03")*A(2).sqrt() < A(".1")
    local = 1460*12**2*(9000*(101+16*A(".03"))*e*Q**A("1.5")+2*(8*I).sqrt())
    assert 10/A(3).sqrt()+A(".05")+5 < 12
    assert A(".05")*A(3).sqrt()/400 > A(".0002")
    print("Mismatch", local)
    assert local < A("2e-9") < 1/A(2000)
    assert 1/A(2000)/(2*pi)+A("-12.5").exp()+200*e < A("1e-4")


def continuation():
    loss = A("5e-44")
    assert A(".99")*A("8e-33")*A("36e-12")*A(".26") > loss
    assert A(".009")*A("1e-13")*A("36e-12")*A(".26") > loss
    assert A(".9")*A(".1")*A("1e-39")*A(".26")/100 > loss
    lam = (4*loss.sqrt()).sqrt()+e
    assert lam < A("3e-11")
    assert (4*lam**2+1100*32*lam)/2+66*A(-512).exp()*10**65 < A("5.3e-7")
    assert A(2).sqrt()*A("5.3e-7")/(A(".8")*A(".99")) < A("1e-6")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for test in (matched, translated, fitting, packing, binary, transport, continuation):
        test()
    print("Unrestricted near-one checks passed for e <= 1e-49")
