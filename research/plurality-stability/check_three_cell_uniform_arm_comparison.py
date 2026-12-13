"""Directed scalar checks for UA1–UA4. The geometric arguments are in the note."""
from flint import arb, ctx


def verify():
    if not __debug__:
        raise RuntimeError("Run without -O")
    ctx.prec = 160
    a = arb
    pi = a.pi()
    phi = 1/(2*pi).sqrt()
    r = a(".9")
    h = (1-r*r).sqrt()
    assert h < a(".436") and h/(1+r) < a(".23") and h/r < a(".485")
    assert phi-(2*pi).sqrt()/(6*a(3).sqrt()) < a(".158")
    assert 2*phi*a(".485")*a(".158") < a(".062")
    assert a(".485")**2/12 < a(".02") and (r/h)**2/2 > 2
    assert a(".75")/(2*pi) > a(".119")
    assert a("1.5")/(pi*(1+r)) < a(".252") and 2/(pi*(1+r)) < a(".34")
    p = a("2e-13")
    assert a(".371")*p+a("1.02")*phi < 4*a(".115") and 4*p < a("1e-12")
    assert a(".371")+17 < 152*a(".115") and (152*p)**2 < a("1e-20")

    for u, alpha, beta, b, low, cb, cm in (
        (a("1e-12"), a("1.35"), a(1)/3, a(".90"), a("6.1"), a(".021"), a("1.5")),
        (a("1e-20"), a("1.6"), a(".4"), a(".94"), a("8.5"), a(".00003"), a(".0004")),
    ):
        q = 1-alpha/2
        R = (-alpha*u.log()).sqrt()
        v = u.sqrt()
        assert R > low and q > -1/(2*u.log()) and q < a(".5")
        # (5), using P <= sqrt(U). All powers tested at their largest U.
        assert (a(".5")/R+a(".23")*(1+(a(".11")+v)/R))**2/2 < a(".054")
        assert 2*pi < 7 and h/4 < a(".11")
        assert (a(".11")+v)*(R+a(".11")+v)/R**2 < a(".021")
        assert 7*h/(8*pi) < 2 and (v*R+u/2).exp() < 2
        assert 28*pi+2/R < 120
        assert a(".5")-a(".075")*alpha > -1/(2*u.log())
        assert 120*R*u**(a(".5")-a(".075")*alpha)+u**((alpha-1)/2) < cb
        c = b+a(".022")
        assert (a(".04")+h/5+v)/R < a(".022")
        assert (1-c*c)*R**2/2 > 2
        assert a(".04")/5*a("-.02").exp()/(4*pi**2) > a(".00018")
        assert 1-alpha*c**2/(1+r) > 0
        assert a(".00018") > u**(1-alpha*c**2/(1+r))
        # Delay, annular angle separation and coarea losses in (6)–(7).
        assert phi*a("-.125").exp() > a(1)/3 and 3*u < u**beta
        assert 6*R*u**q < a(".01") and a(".005").exp() < 2
        assert 2*(6*u**(1-beta)).sqrt() < a(".1")
        assert 2*(a(12).sqrt()*u**(q/2)+6*u) < a(".1")
        inner = u**(2*beta-a(".5"))
        outer = u**(alpha*b*b/2-a(".5"))
        assert 2*beta > a(".5") and alpha*b*b > 1
        tail = inner/2+outer
        assert a(".65")/(2*pi)+v*(tail+1+cb) < a(1)/3
        assert 2*((3*R+10)*v+2*inner+outer)+tail/phi < cm
        assert 48*phi+tail < 21 and (cm+8+(1+cb)/phi)/phi < 40
        assert 12+80*phi < 50 and cb+21+80/(2*pi) < 50

    # Recover the linear displacement in the second row.
    v = a("1e-10")
    assert v+(50*v).sqrt() < a(".00008")
    assert 10+4*40+phi*40**2/2 < 1000
    assert 4*40+phi*40**2/2 < 2000
    assert a(".0004")+(a(".00008")+a(".00003"))/phi+4000*v < a(".001")
    assert 3*(a(".001")+1000*v) < a(".005")
    # Centered ray marginal, quadratic remainder and absorption.
    lo = phi*a(6).sqrt()*a(".5")**a("1.5")/6
    hi = (phi*a(-1).exp()/128+a(".02")**2*2*phi).sqrt()
    assert lo+hi+6*phi*v < a(".1")
    assert a("1.5")*a(".062")/(pi*(1+r)) < a(".016")
    assert a(".2")*a(3).sqrt()/(pi*(1+r)) < a(".059")
    assert a(".01")/(pi*(1+r)) < a(".0017")
    assert phi*a("-.5").exp() < a(".25") and a(".25")/r**2+a(".5") < 1
    assert 3+8*phi < 10
    assert 3+a(10).sqrt()+(6*v+40)*(phi+a(".5")) < 100
    assert (2+4*100)/pi < 1000 and 1/(8*pi)-3000*v > a(".039")
    assert a(".059")**2 < 4*a(".08")*a(".011")
    assert r*a(".039")-a(".016")-a(".011")-a(".0017") > a(".004")

    # Translation test and continuation on the added interval.
    e = a("1e-85")
    regret = a("2e-49")
    d = 4*regret.sqrt()
    lam = a("1.5e-12")
    assert 6*phi+1 < 4 and d < a("2e-24") and d.sqrt()+e < lam
    assert (a("1.5")*3).sqrt()*phi/2-(3*d).sqrt() > a(".4")
    cost = (4*lam**2+1100*32*lam)/2+2*(32+a(1)/32)*a(-512).exp()*10**115
    assert cost < a("3e-8") and 2*cost*a("1.01")/(a(".8")*a(".95")) < a("1e-6")
    depth = (3*10**51*e)**(a(3)/7)+6*e
    assert depth < a("8e-15") and 2*depth/a(3).sqrt() < p
    for radius, density, gap in [(12, a("8e-33"), 1), (a("7.11"), a("1e-13"), a(".01"))]:
        assert (-((radius+a("1e-7"))**2)/2).exp()/(2*pi) > density
        assert (gap-a("1e-7"))*density*a("1e-14")/20 > regret
    assert 6/a(26).sqrt()-a("1.01") > a(".16")
    assert a("6.1")*(1-e*e/2) > 6 and 12*(1-e*e/2)-6 > 5
    mass = a(-72).exp()
    assert 6*10**5*mass < a("1e-14")
    assert a(".01")-7*2*e/25-a("2e-6")-10**27*mass > 0
    # The stronger two-angle assumption gives a larger range for UA4.
    theta = a("1e-50")
    assert -2*(theta*10**22).log() > 11**2
    assert 8000*theta**(a(1)/3) < p and 421000*theta < a("4.211e-45")
    d = a("3e-22")
    assert 4*(421000*theta).sqrt() < d
    assert (a("1.5")*3).sqrt()*phi/2-(3*d).sqrt() > a(".4")
    lam = a("1.8e-11")
    assert d.sqrt()+theta < lam
    cost = (4*lam**2+1100*32*lam)/2+2*(32+a(1)/32)*a(-512).exp()*10**85
    assert cost < a("3.2e-7") and 2*cost*a("1.01")/(a(".8")*a(".95")) < a("1e-6")
    assert a(".002")*a("7.11") < a(".015") and 11*a(3).sqrt()/2/(a("1.04").sqrt()) > 8
    b = a("1e-4")/13
    assert 4*theta < b and theta*13 < a("1e-6")
    assert 8*b*b*mass/5600 > 421000*theta
    assert a(".01")-7*2*theta/25-a("2e-6")-10**27*mass > 0
    print("UA1–UA4 scalar inequalities passed")


if __name__ == "__main__":
    verify()
