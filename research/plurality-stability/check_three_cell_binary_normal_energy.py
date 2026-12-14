"""Directed margins for the unrestricted near-one comparison using binary normals."""
from flint import arb as A, ctx

ctx.prec = 180
pi = A.pi()
f = 1/(2*pi).sqrt()
e = A("1e-53")
R = A("1e19")
U = A(".08")*R
spacing = 3*10**17*e
b = A("5e-23")


def fitting():
    # Physical winner disks up to radius 1e-7.
    assert (-A(".00005")).exp() > A(".999")
    assert A(".00005").exp() < A("1.001")
    assert 102*A("3.6e-7") < A(".00005")
    assert 102*A("3e-6") < A("1.01").log()
    assert A(".331")-A("-4.5").exp() > A(".16")
    k = lambda d: (A(".999")*A(d)-A(".6")*A("3.6036e-7")*pi.sqrt())/(3*A("1.001")*A(".411"))
    assert k(".84")*100 > 20
    assert (k("1.36")*(1-A(300)/16000)/2)**2 > A(".26")
    for scale, delta, lam, m in (
        (2*b, A(1)/(6*10**17), A("1.1e-13"), A(".2")),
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
    assert 4*(A(".4")+6/(3*A(10)**17)) < A(3).sqrt()


def packing():
    assert 14*200/A(11)+1 < 257
    assert 4*49*257*27/A(".03")**2*2 < A("3.1e9")
    assert A(".26")*A(".36")**2 > A(".03")+36*e/b
    assert A(".72")+12*e/b < A(3).sqrt()/2
    assert A(".26e-16")*A("1e-7")/2*A("2e26") > 257
    assert A("2e26")*b+A("3.1e9") < A("3.11e9")
    coef = A("3.11e9")/b
    feedback = 400*spacing*coef
    assert feedback < A(".08")
    assert 700*e/spacing+400*A(".16") < 90*(1-feedback)
    assert 90*spacing*coef < A(".061")
    loss = 257*100*spacing
    assert 4*loss.sqrt() < A("1e-8")
    assert A(".0009")*A("1e-10")*A("1e-14")/20 > loss
    assert 1340 < 2000*(1-feedback) and 257*3000 < 10**6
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
    assert err < A("2e-26") and A(".0043")*2*f > A(".00323")
    for frac, slope, coeff, limit in (
        (".02", ".009", "5e-20", "1e-8"),
        (".005", "2e-8", "5e-25", "1e-13"),
        (".002", "2e-13", "2e-29", "4e-18"),
        (".001", "8e-18", "1e-33", "2e-22"),
        (".001", "4e-22", "5e-38", None),
    ):
        a = A(coeff)
        assert A(slope)/(1+A(frac)*R-3*H)+3*A("1e-51")/A(".39") < a
        if limit:
            assert 2*(100*230*a*H**3+A("1e-40"))+err+A("1e-32") < 2*f*A(limit)
        else:
            assert 46*a*(3*H+(3*H)**2//4) < A("1e-31")
    assert 10**4*e*R+10**8*R*A(-5000).exp() < A("2e-30")
    assert 2*e*R+20*A("1e-31")+150*e+A("1e-100") < A("3e-30")
    assert 70*A("1e-31")+510*e+A("1e-100") < A("1e-29")
    assert 3*A("1.2e-28") < A("4e-28")
    assert (A("1.2e-28")+3*A("1.001")*A("4e-28"))/2 < A("7e-28")
    assert 3*(120*A("1.5e-27")+A("1e-31"))/A(".8") < A("1e-24")
    assert 200*A("1e-24") < A("3e-22")
    I, Q = A("1e-42"), 2*R
    assert A("3e-22")**2+pi*(A("1.001")*R)**2*A(-5000).exp() < I
    assert (A(".03")*e+e**2*Q)*Q**2 < A("1e-13")
    local = 20000*(420*3000*e*Q**2+(32*I*Q).sqrt())
    print("Mismatch", local)
    assert local < 1/A(2000)
    assert 1/A(2000)/(2*pi)+A("-12.5").exp()+200*e < A("1e-4")


def continuation():
    loss = A("1e-47")
    assert A(".99")*A("8e-33")*A("1e-14")*A(".26") > loss
    assert A(".009")*A("1e-13")*A("1e-14")*A(".26") > loss
    assert A(".9")*A(".1")*A("1e-39")/2000 > loss
    lam = (4*loss.sqrt()).sqrt()+e
    assert lam < A("4e-12")
    assert (4*lam**2+1100*32*lam)/2+66*A(-512).exp()*10**65 < A("8e-8")
    assert A(2).sqrt()*A("8e-8")/(A(".8")*A(".99")) < A("1e-6")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for test in (fitting, packing, binary, transport, continuation):
        test()
    print("Unrestricted near-one checks passed for e <= 1e-53")
