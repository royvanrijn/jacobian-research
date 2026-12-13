"""Directed checks for the planar centroid penalty and three-cell application."""
from flint import arb as A, ctx
import check_three_cell_sector_escape as se
import check_three_cell_network_interactions as ni

ctx.prec = 176
pi, f, P = ni.pi, ni.f, ni.P
rho = ni.density
u = A("1.8e-6")
r = 1-u*u
L = A(".00026")


def phi(t):
    return ni.phi(t)


def tail(t):
    return ni.tail(t)


def variation():
    a = A(".06")
    p = P+a*P**2/2
    q = (p/12).sqrt()
    assert phi(A(".431")) > A(".3635") and tail(A(".431")) < 1/A(3)
    assert 1/A(3)-(2/A(3)).sqrt()*q > tail(A("1.1")) and phi(A("1.1")) > 1/A(5)
    q1 = ((p-A("1.5")*A(".3635"))/(12-A("1.25"))).sqrt()
    assert q1 < 1/A(12)
    assert A(3)/(4*pi.sqrt())-A(".685")/8 > 1/A(3)
    assert A(2).sqrt()*2*phi(A(1)) < A(".685")
    assert 9*P/2 < 3
    q = (a*P**2/18).sqrt()
    assert 1/A(3)-(2/A(3)).sqrt()*q > A(".30") > tail(A(".6"))
    assert 1/A(3)+(2/A(3)).sqrt()*q < A(".37") and phi(A(".6")) > A(".25")
    assert tail(A(".72")) < A(".24") and 2*phi(A(".72")) > p
    assert 3*(P+p)*a < 18
    d = 2-(3*A(".3635")-4*q*q-A(".432")*A("1.5").sqrt()*q)/p
    assert P*A(7).sqrt() < A("1.6")
    z = p+24*q*A(".685")+a*A("1.6")
    assert 2*z*a < 1 and z < A("1.28")
    assert d < A(".248") and a*p/(1-2*z*a) < A(".0433")
    d, F = A(".248"), A(".0433")
    c = (1-d)/2-d*d
    H = 2/(1-d)
    for cap in ("1.715", "1.301", "1.080", ".988"):
        B = (1+d*d)*H*F
        J = (H.sqrt()+1)*(H*F/c).sqrt()
        print("Matrix norm squared cap and trace ratio", H, B+J)
        assert B < 1 and B+J < A(cap)
        H = 1+(1+d)*J*J*d/(1-B)
    assert B+J < 1


def price():
    k = 1/(2*f)
    t = A(".00062")
    assert pi * 2 > 6 and 72*k*A(".061") < A("5.51")
    assert 2*(-(12-11*u)**2/2).exp() < A("1e-24")*f
    assert (301*u).exp()*625/(A(".29"))*3/(2*pi) < 1100
    assert 1101*u+A(".4")*t < A(".003")
    # Retained level, translated mass error, and discarded level.
    err = 6*((1101*u+A(".8")*t)*A(".64")*u+A(".16")*t*t)+A("1e-24")
    assert 9*P < 6
    # W contribution on radius nine and the two exterior tails.
    tail = k/A("9.99e-8")*(145*(-(9-t)**2/2).exp()+t*(9+1/A(9))*A("-40.5").exp())
    assert (9*t).exp()*81/2 < 41
    slope = (err+tail+41*t*t*P+(9*t).exp()*A("5.51")*u)/t
    assert slope < A(".033")
    assert A(2).sqrt()*slope/((1+r)*A(".4")*k*r) < A(".048")
    b = A("1.07")
    assert b**3+3*b+9/b+15/b**3 < 30 and 96/b**4 < 100
    assert f*(b-1/b)-8*u*u-200*u**3 > A(".048")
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
    loss = 1900*u+A("1e-20")/A("9.99e-8")
    assert (P*loss-A(".075")+A(".136")*A("25.35"))/(1-u*loss) < A("3.38")
    assert (240*u).exp() < A("1.01") and f*(-(1+12*u)**2/2).exp() > A(".2")
    D = 114*u
    assert 2*P-14*D > A("1.19") and (2*P*14*D).sqrt() < A(".06")
    for y in [A(".019"), A(".06")]:
        assert A("1.19")*(A(".076")*y-A(".08")*A(".076")**2)-y*y > D
    assert 1/(2*P-14*D-1/A("2.72")) < A("1.22")
    assert (P-140*u-A(".019"))/A(2).sqrt() > A(".4")
    assert (140+A(".001")+A("3.39"))*u < L


def seed(R, b):
    assert b > 600*u and b < A(".201")
    w = b*(R+b/2)
    assert w < A(".68")
    q = A("1.5")*w
    start = (A("1.36")*b*(1-(-q).exp())/q-A(".00149")-
             A(".3")*pi.sqrt()*b*b*(w/2).exp())/(6*A(".411"))
    assert start > 0
    square = (start**2-A(".0001")*u/rho(R))*(-R*b).exp()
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
    assert lower > 0 and lower**2/(2*y*a) > A(".00030") > L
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
    assert cost > A(".00030") > L


def geometry():
    assert 4*u/(2*r) < A(".0001") and (4*3*u+10*u*u)/r < A(".000024")
    assert A(".000024").exp()*(f+A(".011")) < A(".411")
    assert A("1.36")*(600*u+A(".000024")*A(".2")) < A(".00149")
    assert r*A(".14")-3*u > A(".139") and (3*u/A(".139")).asin() < A(".01")
    last = A(".139")
    for R,d,b in [(180,118,18),(250,153,18),(400,213,20)]:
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
    C, rad = A("1.59"), A("1.071")
    assert C/r+A("1.07") < A("2.67") and C/r-C < A(".001")
    for R,d,b,a in [(1200,287,15,280),(1500,350,15,345),(1800,480,20,475),
                    (2100,690,30,680),(2400,1020,50,950),(2550,1490,70,1000),(2670,1820,75,1000)]:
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
    se.h, se.r = u, r
    se.density()
    se.entrance()
    se.arms()
    se.signed()
    for b, l, v, goal in [(".055", ".81", "1.23", ".08"), (".01", ".99", "1.01", ".16")]:
        b,l,v,goal = map(A,[b,l,v,goal])
        for c in [A(".84"),A("1.36")]:
            k=(l*c-A(".6")*v*b*pi.sqrt())/(3*v*A(".411"))
            if c < 1:
                assert 400*k > 100
            else:
                assert (k*(1-600*u/b)/2)**2 > goal
    assert (120*u).exp() < 1+121*u and 120+144*u < 121
    assert 3*f**3/r-A(".075") < A(".116")
    tail = 2*ni.phi(A(10))/10
    # Symmetric pair density loss <= (72+18 z^2) h^2.
    loss = 90+tail/A("9.99e-8")**2
    debit = 121*(3*f**3+A(".116"))+A("1e-21")/A("9.99e-8")
    assert (P*loss+debit)/(1-u*u*loss) < 93
    assert 12*A("-60.5").exp() < A("1e-10")*A("9.99e-8")**2
    assert A("3.39")+6*16*u < A("3.4")
    assert 5*A("3.4")*u+A("1e-10") < A(".0001")
    assert 60*A("3.4")*u+A("1e-10") < A(".001")
    assert 114 > 100*A("3.39")/3+800*16*u+A("1.7")*A(".001")
    assert (100*A("93.1")/3+800*16*u*u+A("1.7")*A("1e-10")) < 3110
    assert A("1.2")*3110 < 3740
    assert (3740+94)*u*u+A("1e-19") < A("5.2e-8")
    assert A(".16")*rho(A(".61"))*A(".014")*A(".01")**2 > 3740*u*u
    assert 14*20*u < A(".2")
    # Integrate the sum of the three directions via the signed moment.
    assert 3*f/4*u*u*(-1/(8*u*u)).exp() < A("1e-10")*A("2e-13")
    assert f/4*A(18).sqrt()*(1+1/(2*f)) < 2
    for v, extra, cap in [("45",10,56), ("132",0,135), ("670",0,685)]:
        assert (1+u*u/4)*(A("1.004")*A(v)+extra) < cap
    assert (1+u*u/4)*A(".004")*A("5.3")+2*u*u.sqrt()+u*u < A(".085")
    assert (1+u*u/4)*A(".024")+u*u+A("1e-10") < A(".025")
    assert A(".32")*A(".025") < A(".009")
    print("Signed comparison through theta = 1.8e-6")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    variation()
    ni.rows()
    ni.moments()
    price()
    perimeter()
    signed_comparison()
    geometry()
