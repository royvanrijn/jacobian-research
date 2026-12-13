"""Directed checks for the translated rounding and directional flux estimates."""
from flint import arb as A, ctx
import check_three_cell_sector_escape as se
import check_three_cell_network_interactions as ni

ctx.prec = 176
pi, f, P = ni.pi, ni.f, ni.P
rho = ni.density
u = A("1e-7")
r = 1-u*u
L = A(".00027")


def price():
    k = 1/(2*f)
    t = A(".00015")
    assert pi * 2 > 6 and 72*k*A(".061") < A("5.51")
    assert 2*(-(12-11*u)**2/2).exp() < A("1e-24")*f
    assert (301*u).exp()*625/(A(".29"))*3/(2*pi) < 1100
    assert 1101*u+A(".4")*t < A(".001")
    # Retained level, translated mass error, and discarded level.
    err = 6*(1101*u+A(".4")*t)*(A(".64")*u+A(".4")*t)+A("1e-24")
    assert 9*P < 6
    # W contribution on radius nine and the two exterior tails.
    tail = k/A("9.99e-9")*(145*(-(9-t)**2/2).exp()+t*(9+1/A(9))*A("-40.5").exp())
    assert (9*t).exp()*81/2 < 41
    slope = (err+tail+41*t*t*P+(9*t).exp()*A("5.51")*u)/t
    assert slope < A(".0082")
    assert A(2).sqrt()*slope/((1+r)*A(".4")*k*r) < A(".012")
    b = A("1.03")
    assert b**3+3*b+9/b+15/b**3 < 30 and 96/b**4 < 100
    assert f*(b-1/b)-8*u*u-200*u**3 > A(".012")
    print("Tilt slope", slope)


def perimeter():
    # MR5, small-width branch with its upper limit replaced by u.
    assert 2*f < A(".79789") and 3*P/pi < A(".572")
    assert 2*f*A("-.5").exp() < A(".484")
    a, b = A(".333332"), A(".417")
    assert 1/A(3)-A(".4")*u > a > A(".79789")*b
    assert 3*(A("1.5")-(-A(".431")**2/(1+r)).exp())/(2*pi*r) < A(".30")
    coeff = [a, -A(".572"), -A(".484")-A(".8")*(A(".79789")-A(".572")), A(".8")*A(".484")]
    I = sum(x*(b**(j+2)/(j+2)-b**(j+4)/(j+4)) for j, x in enumerate(coeff))
    tilt = (144*u*u/4+A("11.1")*u*b+u*u*b*b/2).exp()
    assert I > 0 and 4*pi*A(".0601")*tilt/(3*r*r*(1-f*f/3)*I) < A("25.35")
    z, c = A(".431"), A(".046")
    shift = f*11*u/(1+r)
    assert ni.tail(z) < 1/A(3)-A(".20")*u-shift
    assert A(".5")+A(".30")*u+shift < 1-ni.tail(z)
    a = A("1.35")
    integral = f-(a*ni.tail(a)+f-ni.phi(a))/2+a*c
    q = ((111*u).exp()-1)/10
    assert (integral+q/4)/f < A(".71") and 2*(A(".25")+c)*(1+2*f*q) < A(".71")
    assert (-3/(2*pi**2)+3/(2*pi*A(".75").sqrt())*
            (A(".25")-(r/2).asin()/(2*pi)))/(2*f) < -A(".075")
    loss = 1900*u+A("1e-20")/A("9.99e-9")
    assert (P*loss-A(".075")+A(".136")*A("25.35"))/(1-u*loss) < A("3.38")
    assert (240*u).exp() < A("1.01") and f*(-(1+12*u)**2/2).exp() > A(".2")
    assert (600*A("3.39")+20000*16*u+A("1.7")*37) < 2100
    D = 2100*u
    assert 2*P-14*D > A("1.19") and (2*P*14*D).sqrt() < A(".06")
    for y in [A(".019"), A(".06")]:
        assert A("1.19")*(A(".076")*y-A(".08")*A(".076")**2)-y*y > D
    assert 1/(2*P-14*D-1/A("2.72")) < A("1.22")
    assert (P-2562*u-A(".019"))/A(2).sqrt() > A(".4")
    assert (2562+37+A("3.39"))*u < L


def seed(R, b):
    assert b > 5000*u and b < A(".201")
    w = b*(R+b/2)
    assert w < A(".68")
    q = A("1.5")*w
    start = (A("1.36")*b*(1-(-q).exp())/q-A(".00069")-
             A(".3")*pi.sqrt()*b*b*(w/2).exp())/(6*A(".411"))
    assert start > 0
    square = (start**2-4*u/rho(R))*(-R*b).exp()
    assert square > 0
    return square


def strip(R, d, b):
    D = d-b
    assert seed(R,b) > 2*b*L/rho(R+b)
    y = A(".09")
    a = cost = A(0)
    for i in range(150,0,-1):
        q = rho(A(".52")*R+b+A(i)/100)*(-D*D/2).exp()
        a += y*q/100
        assert a < q
        cost += q*(1-(1-(a/q)**2).sqrt())/100
    lower = a*D-L-cost
    assert lower > 0 and lower**2/(2*y*a) > A(".00032") > L
    print("Strip cost", lower**2/(2*y*a))


def disk(R, d, b, stop, one):
    v = seed(R,b).sqrt()
    assert b < stop and stop < d
    cost = A(0)
    t = b
    denom = 1+A(3).sqrt() if one else A(2)
    factor = A(1) if one else A(".5")
    for i in range(1,81):
        z = b+i*(stop-b)/80
        cost += v*v*((d-t)*rho(R+t)-(d-z)*rho(R+z))
        v += ((pi.sqrt()-factor*L/rho(R+z)/v)/denom).max(0)*(z-t)
        t = z
    cost += (d-stop)*rho(R+stop)*v*v
    print("Disk cost", R, cost)
    assert cost > A(".00039") > L


def geometry():
    assert 4*u/(2*r) < A(".0001") and (4*3*u+10*u*u)/r < A(".000002")
    assert A(".000002").exp()*(f+A(".011")) < A(".411")
    assert A("1.36")*(5000*u+A(".000002")*A(".2")) < A(".00069")
    assert r*A(".14")-3*u > A(".139") and (3*u/A(".139")).asin() < A(".01")
    last = A(".139")
    for R,d,b in [(180,118,16),(250,153,18),(400,213,20)]:
        R,d,b = (A(x)/1000 for x in (R,d,b))
        assert last*(A(3).sqrt()/2-A(".01")) > d
        strip(R,d,b)
        last = R
    for R,d,b,a in [(600,340,20,330),(1000,510,20,490),(1500,850,40,700),
                    (1900,1270,50,850),(2200,1600,70,900)]:
        R,d,b,a = (A(x)/1000 for x in (R,d,b,a))
        assert last*(A(3).sqrt()/2-A(".01")) > d
        disk(R,d,b,a,True)
        last = R
    last = A(0)
    C, rad = A("1.56"), A("1.031")
    assert C/r+A("1.03") < A("2.6") and C/r-C < A(".001")
    for R,d,b,a in [(1200,300,15,295),(1500,365,15,360),(1800,510,20,500),
                    (2100,740,30,730),(2400,1060,50,950),(2600,1550,70,1000)]:
        R,d,b,a = (A(x)/1000 for x in (R,d,b,a))
        if last.is_zero():
            assert C*(A(3).sqrt()/2-A(".01"))-rad > d
        else:
            assert last**2 > C*C-rad*rad
            angle = ((last**2+C*C-rad*rad)/(2*C*last)).acos()
            assert last*(pi/3-A(".01")-angle).sin() > d
        disk(R,d,b,a,False)
        last = R
    assert A("2.2")*r-2 > A(".19") and 8*u*u/A(".19")**4 < 5/A(648)



def signed_comparison():
    # The density, depth and late-return checks are uniform with this change.
    se.h, se.r = u, r
    se.density()
    se.entrance()
    se.arms()
    se.signed()
    assert (12*10*u).exp() < 1+121*u and 120+144*u < 121
    assert 3*f**3/r-A(".075") < A(".116")
    tail = 2*ni.phi(A(10))/10
    loss = 4000*u+tail/A("9.99e-9")
    debit = 121*(3*f**3+A(".116"))*u+A("1e-21")
    assert (P*loss+debit)/(1-u*loss) < A(".00025")
    assert 11*A("-60.5").exp() < A("1e-10")*A("9.99e-9")
    assert 600*A(".000251")+20000*16*u+A("1.7")*A(".001") < A(".19")
    assert A("1.2")*A(".19") < A(".23")
    assert (A(".23")+A(".000251"))*u+A("1e-19") < A("5.2e-8")
    assert A(".22")*rho(A(".61"))*A(".014")*A(".01")**2 > A(".23")*u
    assert 14*20*u < A(".2")
    # q(rs/h) envelope times phi(s), including the tail s>1/2.
    assert f/4*(A(".008")+3*(-1/(8*u*u)).exp()) < A(".001")
    assert f/4*A(18).sqrt()*(1+1/(2*f)) < 2
    assert A(".004")*A("5.3") + 2*u*u.sqrt() < A(".085")
    assert A(".32")*(A(".024")+A(".001")*u*u/A("2e-13")) < A(".009")
    print("Signed comparison closes through theta = 10^-7")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ni.rows()
    ni.moments()
    price()
    perimeter()
    signed_comparison()
    geometry()
