"""Directed margins for the unrestricted near-one comparison using perimeter before tilt."""
from flint import arb as A, ctx

ctx.prec = 180
pi = A.pi()
f = 1/(2*pi).sqrt()
e = A("2e-48")
R = A("1e19")
U = A(".08")*R
spacing = 9*10**16*e
b = A("2.4e-22")


def fitting():
    # Physical winner disks up to radius 8e-6.
    assert (-A(".0009")).exp() > A(".999")
    assert A(".0009").exp() < A("1.001")
    assert 102*A("8e-6") < A(".0009")
    assert 102*A("3e-6") < A("1.01").log()
    assert A(".331")-A("-4.5").exp() > A(".16")
    k = lambda d: (A(".999")*A(d)-A(".6")*A("8.008e-6")*pi.sqrt())/(3*A("1.001")*A(".411"))
    assert k(".84")*100 > 20
    assert (k("1.36")*(1-A(300)/16000)/2)**2 > A(".26")
    for scale, delta, lam, m in (
        (2*b, A(1)/(18*10**16), A("3.5e-13"), A(".2")),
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
    assert 4*(A(".4")+6/(9*A(10)**16)) < A(3).sqrt()


def packing():
    p = 3*f/2
    assert A(".49")+6*e/b < A(".5")
    assert A(".26")*A(".49")**2-300*e/b > A(".06")
    assert 2*(4*A(".06")-6*A(".06")**2/(pi/4)) > A(".42")
    assert (-101*b).exp() > A(".99")
    assert A(".105")*A(".99")**2 > A(".1")
    t = 4000*spacing/b
    y = (700*e+t*p)/(1-t)
    cap = A(".000019")
    assert t < 1 and y < A("1.81e-6") and y/cap < A(".096")
    assert A(".99")-y/cap > A(".89")
    D = 200*cap/11
    assert 2*p*14*D < A(".077")**2
    # PP (3), integrated WD1 Hessian with increasing majorant.
    bound = A(0)
    for i in range(1, 101):
        k = 1-A(".18")*i/100
        v = 2*f*(1-k)/k
        H = p/k*((1-2/pi)/(2*k*k)+2*v*v+v*f*(v/k+2*f+v)**2)
        bound += (201-2*i)*H/10000
    assert bound < A(".17") and 2*f < 1
    assert A(".18")*(A(".045")-cap/276)-A(".17")*A(".18")**2/2 > 14*D
    assert 200/A(11)+A(".18")/(276*A("2.64")) < 23*(2*p-14*D-1/A("2.64"))
    assert A(".26")*A(".42")**2 > A(".045")+600*e/b
    assert A(".84")+12*e/b < A(3).sqrt()/2
    assert A(".92")+6*e/b < A(".921")
    assert (1+4*A("1.421"))**2 < 46
    assert A("-.0004").exp() > A(".99")
    assert A(".26e-16")*A("1e-7")/2*A("2e26") > 257
    charge = 2*46*24*A(".921")**3/(A(".89")*A(".99")*A(".045")**2)
    assert A("2e26")*b+charge < A("1.05e6")
    coef = A("1.05e6")/b
    feedback = 400*spacing*coef
    assert feedback < A(".316")
    assert 700*e/spacing+400*A(".16") < 100*(1-feedback)
    assert 100*spacing*coef < A(".079")
    assert 110*spacing < cap and 2000*e < cap
    loss = 24*110*spacing
    assert 4*loss.sqrt() < A("1e-8")
    assert A(".0009")*A("1e-10")*A("9e-14")*A(".26") > loss
    assert 1340 < 2000*(1-feedback) and 24*2000 < 5*10**4
    print("Preliminary expectation, tilt charge, feedback", y, charge, feedback)


def transport():
    H = 128
    assert 2*U*e < A("1e-7") and 10*R*e < A("1e-27")
    assert 2*(e*A(".01")+e**2*(2*R+1)+A("1e-100")) < A("1e-48")
    assert 100*e*2*H**2+800*e*H+A("1e-100") < A("1e-40")
    err = 10**6*(2*(e*R+100*(e*R)**2)+100*e*R+R*A(-256).exp())
    assert err < A("2.1e-21") and A(".0043")*2*f > A(".00323")
    for frac, slope, coeff, limit in (
        (".02", ".009", "5e-20", "1e-8"),
        (".005", "2e-8", "5e-25", "1e-13"),
        (".002", "2e-13", "2e-29", "4e-18"),
        (".001", "8e-18", "1e-33", "3e-21"),
        (".001", "6e-21", "7e-37", None),
    ):
        a = A(coeff)
        assert A(slope)/(1+A(frac)*R-3*H)+3*A("1e-48")/A(".39") < a
        if limit:
            assert 2*(100*230*a*H**3+A("1e-40"))+err+A("1e-27") < 2*f*A(limit)
        else:
            assert 46*a*(3*H+(3*H)**2//4) < A("2e-30")
    assert 10**4*e*R+10**8*R*A(-5000).exp() < A("3e-25")
    assert 2*e*R+20*A("2e-30")+150*e+A("1e-100") < A("1e-28")
    assert 70*A("2e-30")+510*e+A("1e-100") < A("2e-28")
    assert (A("3e-25")+3*A("1.001e-28")+6*A("1e-28")/R)/A(".1") < A("1.2e-23")
    assert 3*A("1.2e-23") < A("4e-23")
    assert (A("1.2e-23")+3*A("1.001")*A("4e-23"))/2 < A("7e-23")
    assert A("4e-23")+A("7e-23") < A("1.5e-22")
    assert 3*(120*A("1.5e-22")+A("2e-30"))/A(".8") < A("1e-19")
    assert 200*A("1e-19") < A("3e-17")
    I, Q = A("1e-32"), 2*R
    assert A("3e-17")**2+pi*(A("1.001")*R)**2*A(-5000).exp() < I
    assert (e*Q)**2 < A("1e-9")
    assert A(".03")*A(2).sqrt() < A(".1")
    local = 1460*12**2*(9000*(101+16*A(".03"))*e*Q**A("1.5")+2*(8*I).sqrt())
    assert 10/A(3).sqrt()+A(".05")+5 < 12
    assert A(".05")*A(3).sqrt()/400 > A(".0002")
    print("Mismatch", local)
    assert local < A("4e-8") < 1/A(2000)
    assert 1/A(2000)/(2*pi)+A("-12.5").exp()+200*e < A("1e-4")


def continuation():
    loss = A("1e-43")
    assert A(".99")*A("8e-33")*A("64e-12")*A(".26") > loss
    assert A(".009")*A("1e-13")*A("64e-12")*A(".26") > loss
    assert A(".9e-7")*A(".1")*A("1e-16")*A(".26") > loss
    assert A(".9")*A(".1")*A("1e-39")*A(".26")/100 > loss
    lam = (4*loss.sqrt()).sqrt()+e
    assert lam < A("3.6e-11")
    assert (4*lam**2+1100*20*lam)/2+42*A(-200).exp()*10**49 < A("4.1e-7")
    assert A(2).sqrt()*A("4.1e-7")/(A(".8")*A(".99")) < A("1e-6")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for test in (fitting, packing, transport, continuation):
        test()
    print("Unrestricted near-one checks passed for e <= 2e-48")
