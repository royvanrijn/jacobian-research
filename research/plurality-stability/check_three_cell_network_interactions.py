"""Directed constants for all-network perimeter recovery and local flux."""
from flint import arb as A, ctx

ctx.prec = 176
pi = A.pi()
f = 1/(2*pi).sqrt()
P = 3*f/2
u = A("1e-8")
lo = A("9.99e-14")
L = A("2.7e-5")


def phi(x):
    return f*(-x*x/2).exp()


def density(x):
    return f*phi(x)


def tail(x):
    return (x/A(2).sqrt()).erfc()/2


def rows():
    assert 60**2/2 + 12**2/2 < 1900
    assert 2*phi(A(10))/10+11*A(-50).exp()/(2*f) < A("1e-20")
    for h, z, c, k in [(".008", ".54", ".07", ".88"),
                       ("1e-8", ".431", ".046", ".71")]:
        h, z, c, k = map(A, [h, z, c, k])
        r = 1-h*h
        shift = f*11*h/(1+r)
        assert tail(z) < 1/A(3)-A(".20")*h-shift
        assert A(".5")+A(".30")*h+shift < 1-tail(z)
        assert (phi(z)-11*A(-50).exp())/(2*f) > A(".5")-c
        # Use half the missing tail plus c through 1.35, then full tail.
        t = A("1.35")
        integral = f - (t*tail(t)+f-phi(t))/2 + t*c
        tilt = ((111*h).exp()-1)/10
        assert (integral+tilt/4)/f < k
        assert 2*(A(".25")+c)*(1+tilt*2*f) < k
        print("Endpoint factor below", k)


def moments():
    k = A(".71")
    tail_loss = A("1e-20")/lo
    loss = 1900*u+tail_loss
    assert loss < A(".000021")
    assert 3*f**3*k < A(".136")
    assert (P*loss-A(".075")+A(".136")*A("25.35"))/(1-u*loss) < A("3.38")
    assert 11*A("-60.5").exp() < A(".001")*lo
    assert (600*A("3.39")+20000*16*u+A("1.7")*37) < 2100
    # Polar support Hessian in MR1 at the enlarged starting deficit.
    t, mu = A(".076"), 2*f
    assert 4*(2*P*14*2100*u).sqrt() < t
    z = t*mu/(1-t)
    err = mu*t/(1-t)+z
    H = A("1.5")*f/(1-t)*((1-2/pi)/(2*(1-t)**2)+err**2/2+
                           f*z*(z/(1-t)+mu+z)**2)
    assert H < A(".16")
    assert 1/(2*P-14*2100*u-1/A("2.72")) < A("1.22")
    assert (A("1.22")*2100+37+A("3.39"))*u < L
    print("First Hermite deficit below 2100 h, support Hessian", H)


def local_cost(R, d, b, stop, spectator):
    # The MR2 integral is valid through w=.68, starting at 5000e.
    assert b > A(".001") and b < d and b < stop
    w = b*(R+b/2)
    assert w < A(".68")
    q = A("1.5")*w
    start = (A("1.36")*b*(1-(-q).exp())/q-A(".000070")-
             A(".3")*pi.sqrt()*b*b*(w/2).exp())/(6*A(".411"))
    assert start > 0
    square = (start**2-4*u/density(R))*(-R*b).exp()
    assert square > 0
    root = square.sqrt()
    t = b
    cost = A(0)
    denom = 1+A(3).sqrt() if spectator else A(2)
    factor = A(1) if spectator else A(".5")
    for i in range(1, 41):
        z = b + i*(stop-b)/40
        cost += root**2*((d-t)*density(R+t)-(d-z)*density(R+z))
        speed = ((pi.sqrt()-factor*L/density(R+z)/root)/denom).max(0)
        root += speed*(z-t)
        t = z
    return cost + (d-stop)*density(R+stop)*root**2


def escape():
    # Physical radii, depths, starting radii and stopping radii in thousandths.
    spectator = [(200,118,4,118), (350,168,5,160), (800,290,8,250),
                 (1500,650,20,400), (2200,1260,40,500)]
    pure = [(1300,150,5,150), (1500,200,5,200), (1700,260,10,250),
            (2000,310,10,300), (2400,510,10,400), (2700,850,20,500),
            (3000,1250,40,650), (3150,1650,60,650), (3260,2100,70,650),
            (3290,2350,80,650)]
    center, radius = A("1.85"), A("1.4301")
    for single, table in [(True, spectator), (False, pure)]:
        last = A(".139") if single else A(0)
        for row in table:
            R, d, b, stop = (A(x)/1000 for x in row)
            if single:
                assert last*(A(3).sqrt()/2-A(".01")) > d
            elif last.is_zero():
                assert center*(A(3).sqrt()/2-A(".01"))-radius > d
            else:
                assert last**2 > center**2-radius**2
                angle = ((last**2+center**2-radius**2)/(2*center*last)).acos()
                assert last*(pi/3-A(".01")-angle).sin() > d
            cost = local_cost(R, d, b, stop, single)
            assert cost > (A("3.30e-5") if single else A("4.98e-5")) > L, (row, cost)
            print("one label" if single else "two labels", row, cost)
            last = R
    r = 1-u*u
    assert A("2.2")*r-2 > A(".19")
    assert 8*u*u/A(".19")**4 < 5/A(648)
    assert (A("2.2")**2-center**2).sqrt() > 1
    assert A(".14")*r-3*u > A(".139")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rows()
    moments()
    escape()
