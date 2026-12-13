"""Directed constants for minimum-ratio regret and the second perimeter comparison."""
from flint import arb as A, ctx

ctx.prec = 176
pi = A.pi()
f = 1/(2*pi).sqrt()
P = 3*f/2
u = A("1e-9")
lo = A("9.99e-14")
L = A("4.2e-6")


def rounding():
    # Mass and first moment changes from the translated tripod and from RR1.
    assert 18*(601*P/2+2*P**2+200) < 20000
    assert 2*P*A(2).sqrt() < A("1.7")
    assert 2*(-(12-11*u)**2/2).exp() < A("1e-24")*f
    assert A(".5") + A(".5")*f + A(".30")*u < A(".71")
    assert 1/A(".29")*25**2*(301*u).exp()*3/(2*pi) < 1100
    assert A("-60.5").exp() < lo/10000
    assert (11+1/A(11))*A("-60.5").exp() < lo/10000
    assert 2/pi < A(".64")
    assert 72*A(".061")/(2*f) < A("5.51")
    deficit = (600*A("5.51")+20000*1101*u*A(".64")+
               A("1.7")*A("7.1")+361*A("1e-24")/lo)
    assert deficit < 3330
    print("First Hermite deficit coefficient below 3330")


def polar():
    assert 4*(2*P*14*3330*u).sqrt() < A(".031")
    t, mu = A(".031"), 2*f
    z = t*mu/(1-t)
    assert z < A(".026")
    z = A(".026")
    err = mu*t/(1-t)+z
    c = 1-2/pi
    H = A("1.5")*f/(1-t)*(c/(2*(1-t)**2)+err**2/2+
                           f*z*(z/(1-t)+mu+z)**2)
    assert H < A(".14")
    assert 400-8*14 == 288
    assert 1/(2*P-14*3330*u-1/A("2.88")) < A("1.2")
    assert A("1.2")*3330 < 4200
    print("Balanced support Hessian", H, "below .14")


def density(u):
    # Relative Gaussian density, measured at the first endpoint.
    assert 4*u/(2*(1-u*u)) < A(".0001")
    assert (4*3*u+10*u*u)/(1-u*u) < A("1e-6")
    assert (A("1e-6").exp()*(f+A(".01")+A(".0009")+A(".0001"))) < A(".411")
    # At t<=.20 the coefficients are positive even at the last radius.
    assert A("1.36")*(-A("1.5")*A(".68")).exp()-A(".12")*pi.sqrt()*A(".34").exp() > 0
    # Uniform loss in the lower Riemann integral from deletion of [0,5000e].
    assert A("1.36")*(5000*u+A(".0000015")*A(".2")) < A(".000070")
    # Columns are upper radius, test ball radius, depth ceiling.
    rows = [
        (20, 6, ".105"), (130, 8, ".13"), (170, 10, ".159"),
        (200, 10, ".21"), (240, 15, ".31"), (270, 20, ".48"),
        (300, 20, ".90"), (315, 20, "1.37"), (326, 20, "1.94"),
        (329, 20, "2.14"),
    ]
    last = A(0)
    center, radius = A("1.85"), A("1.4301")
    for end, b, d in rows:
        R, b, d = A(end)/100, A(b)/100, A(d)
        w = b*(R+b/2)
        assert w+A(".000001") < A(".68")
        q = A("1.5")*w
        root = (A("1.36")*b*(1-(-q).exp())/q-A(".000070")-
                A(".3")*pi.sqrt()*b*b*((w+A(".000001"))/2).exp())/(6*A(".411"))
        cost = root**2*(d-b)*(-R**2/2).exp()/(2*pi)
        assert root > 0 and cost > L, (end, cost)
        # At |x|>=.139 the third label cannot occur in this wedge.
        assert last.max(A(".139"))*(A(3).sqrt()/2-A(".01")) > d
        if end == 130:
            assert center*(A(3).sqrt()/2-A(".01"))-radius > d
        if end > 130:
            assert last**2 > center**2-radius**2
            angle = ((last**2+center**2-radius**2)/(2*center*last)).acos()
            dist = last*(pi/3-A(".01")-angle).sin()
            assert dist > d, (last, dist, d)
        last = R
    r = 1-u*u
    assert A("1.85")/r+A("1.43") < A("3.29")
    b = A("1.43")
    assert b**3+3*b+9/b+15/b**3 < 28 and 96/b**4 < 80
    assert 3*(A("1.5")-(-A(".431")**2/(1+r)).exp())/(2*pi*r) < A(".285")
    assert f*(b-1/b)-6*u*u-160*u**3 > A(".285")
    assert A("3.29")*r-2 > 1 and A(".14")*r-3*u > A(".139")
    print("Ten depth bounds and the three pure directions passed")


def surface():
    r = 1-u*u
    # D3 and the normalized cut kernel.
    assert (-3/(2*pi**2)+3/(2*pi*A(".75").sqrt())*
            (A(".25")-(r/2).asin()/(2*pi)))/(2*f) < -A(".075")
    assert A(3)*f**3 < A(".191")
    assert A("1.5")*f**3*(-A(".141")**2/(1+r)).exp()*(1-A(-50).exp()) > A(".094")
    tail = 2*f*A(-50).exp()/10
    loss = 4000*u+tail/lo
    assert (12*10/2)**2/2+144/2 < 4000
    assert (A(".191")-A(".075")-A(".094")+P*loss)/(1-u*loss) < A(".0221")
    assert A(".0221")+11*A("-60.5").exp()/lo < A(".023")
    assert f*(-(1+12*u)**2/2).exp() > A(".2")
    assert (240*u).exp() < A("1.01")
    assert A("1.01")*10/(4*pi*A(".2")) < 5
    assert A(".023")*600+20000*16*u+A("1.7")*A(".001") < 14
    assert A("1.7")*60*u < 600
    assert A("1.2")*14 < 17
    assert 17*u+A(".023")*u+A("1e-19") < A("5.2e-8")
    assert A(".22")*(-A(".61")**2/2).exp()*(
        A(".014")*A(".01")**2+(A("1e-6")-A("1e-12"))/3)/(2*pi) > A("4.21e-8")
    assert A(".32")*(A(".028")+u*u/A("2e-13")) < A(".009")
    print("Second perimeter comparison and arm alignment passed")


def junctions():
    a = A("1e-8")
    r = 1-a*a
    assert (12*10*a).exp() < 1+121*a
    assert (-3/(2*pi**2)+3/(2*pi*A(".75").sqrt())*
            (A(".25")-(r/2).asin()/(2*pi)))/(2*f) < -A(".075")
    assert 3*f**3*(1+121*a) < A(".191")
    loss = 4000*a + 2*f*A(-50).exp()/(10*lo)
    assert loss < A(".000041")
    assert (-A(".075")+P*loss)/(1-a*loss) < -A(".0749")
    assert A(".191")*A(".38")/(1-a*loss) < A(".074")
    assert A(".191")*A("3e-8")/(1-a*loss) < A("5.74e-9")
    assert 11*A("-60.5").exp() < A("1e-12")*lo
    assert f*(-(1+12*a)**2/2).exp() > A(".2")
    assert (240*a).exp() < A("1.01")
    assert A("1.7")*60*a < 600
    assert 600*A("5.74e-9")+20000*16*a*a+A("1.7")*A(".001")*a < A("3.45e-6")
    # Polar smallness threshold checked separately for the extended band.
    assert 4*(2*P*14*A("3.45e-6")).sqrt() < A(".031")
    assert 1/(2*P-14*A("3.45e-6")-1/A("2.88")) < A("1.2")
    assert A("1.2")*A("3.45e-6") < L
    assert 3*f**3/r-A(".075") < A(".116")
    assert A("1.5")*f**3*2*A(-50).exp() < A("1e-21")
    assert 120+144*a < 121
    assert (P*loss + (121*(3*f**3+A(".116"))+1)*a+A("1e-21"))/(1-a*loss) < A(".000026")
    assert 600*A(".000027")+20000*16*a+A("1.7")*A(".001") < A(".022")
    assert A("1.2")*A(".022") < A(".027")
    assert (A(".027")+A(".000027"))*a+A("1e-19") < A("5.2e-8")
    assert A(".22")*(-A(".61")**2/2).exp()*(
        A(".014")*A(".01")**2+(A("1e-6")-A("1e-9"))/3)/(2*pi) > A("4.21e-8")
    assert A("1.004")*A(".020")+A(".004")*A(".87") < A(".024")
    assert A(".32")*(A(".024")+a*a/A("2e-13")) < A(".009")
    print("Trivalent endpoint sum and exact cross interaction passed")


def packing():
    assert 2*f < A(".79789") and 3*P/pi < A(".572")
    assert 2*f*A("-.5").exp() < A(".484")
    for h, a, b, goal in [(".008", ".328", ".410", "27.5"),
                          ("1e-8", ".333332", ".417", "25.35")]:
        h, a, b, goal = map(A, [h, a, b, goal])
        r = 1-h*h
        assert 1/A(3)-A(".4")*h > a
        assert 3*(A("1.5")-(-A(".431")**2/(1+r)).exp())/(2*pi*r) < A(".30")
        assert a > A(".79789")*b and 2*f < A(".8")
        c = A(".79789")-A(".572")
        coeff = [a, -A(".572"), -A(".484")-A(".8")*c, A(".8")*A(".484")]
        integral = sum(x*(b**(k+2)/(k+2)-b**(k+4)/(k+4)) for k, x in enumerate(coeff))
        loss = (144*h*h/4 + A("11.1")*h*b + h*h*b*b/2).exp()
        bound = 4*pi*A(".0601")*loss/(3*r*r*(1-f*f/3)*integral)
        assert integral > 0 and bound < goal
        print("Weighted trivalent junction sum below", bound)
    assert A(".38")+A("3e-8")/A("1.2e-9") > A("25.35")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rounding()
    polar()
    density(A("1e-8"))
    surface()
    junctions()
    packing()
