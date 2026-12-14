"""Directed scalar checks for the three paths between principal faces."""
from flint import arb as A, ctx
from check_three_cell_conditional_normals import wd, gp, se, f, P, pi, phi, tail, rho
from check_three_cell_slack_packing import bc

ctx.prec = 176
u, low = A(".0001001"), A(".000039")
r = 1-u*u
eps = A(".00150")


def perimeter():
    gp.angular()
    gp.paths(u, A(".33329"), A(".417"), A("20.4"), True)
    gp.u, gp.r = u, r
    gp.short()
    assert (111*u).exp() < A("1.012")
    assert A("37")*A("1.012") < A("37.4")*A("1.002")
    z = A(".432")
    assert tail(z) < 1/A(3)-A(".20")*u-11*f*u/(1+r)
    assert A(".5")+A(".30")*u+11*f*u/(1+r) < 1-tail(z)
    assert (phi(z)-11*A(-50).exp())/(2*f) > A(".455")
    assert 3*(A("1.5")-(-z*z/(1+r)).exp())/(2*pi*r) < A(".30")
    assert (-3/(2*pi**2)+3/(2*pi*A(".75").sqrt())*
            (A(".25")-(r/2).asin()/(2*pi)))/(2*f) < -A(".075")
    loss = 1900*u+A("1e-20")/low
    debit = 2*f*A(".0601")*A("37.4")*(36*u*u).exp()/r**2
    assert (P*loss-A(".075")+debit)/(1-u*loss) < A("1.834")
    assert 11*A(-60).exp() < A(".001")*low**2

    assert A("1.834")+A(".001")*u < A("1.835")
    assert P+A("1.835")*u < A(".599")
    assert 2*A(".36")-A(".599") > A(".12")
    assert tail(A(".44")) < A(".3327") and phi(A(".44")) > A(".36")
    # Total minor perimeter, mass and first absolute moment.
    assert 3*(A("1.835")+6*A(".00054")**2/low) < A("5.65")
    assert tail(A("3.55")) > A(".00016")
    assert A("5.65")*u/A("3.55") < A(".00016")
    assert 3*(A("1.835")+6*A(".000161")**2/low) < A("5.52")
    assert A("5.52")/A("3.55") < A("1.56")
    assert A("4.5")*A("1.56")+(-A("4.5")**2/2).exp()/(A("4.5")*low)<A("7.26")


def support(d, ymax, top, cap, price):
    d,ymax,top,cap,price = map(A,[d,ymax,top,cap,price])
    x2 = 4*(1+A(2).sqrt())**2*(1-(1-d*u/P**2).sqrt())
    assert P*((1-(1-x2).sqrt())/2).sqrt() < ymax
    H = A(0)
    for i in range(1,101):
        t = i*top/100
        k = 1-t
        v = 2*f*t/k
        H += (201-2*i)*P/k*((1-2/pi)/(2*k*k)+2*v*v+v*f*(v/k+2*f+v)**2)/10000
    print("Support Hessian", H)
    assert H < cap
    g = 2*P-14*d*u
    for y in (top/4,ymax):
        assert g*(top*(y-price*u)-cap*top**2/2)-y*y > d*u
    return (d+top*price/(4-8*cap))/(g-1/(4-8*cap))


def spread():
    assert 200*A("1.835")/11+A(".001") < A("33.4")
    assert support("33.4",".105",".18",".17","0") < 44
    L = A(".0052")
    E = A(".0054")
    assert (44+A("7.26")+A(".001"))*u < L and L+A("1.835")*u < E
    m = P+2*L+121*E
    k = (2*E*m).sqrt()
    delta = (2*E).sqrt()*k+2*((3*L+k*k/4)*(2*E+L)).sqrt()
    assert delta < A(".11")*3*f*f
    assert (-A("1.95")**2/2).exp() > A(".11")
    print("Endpoint flux loss", delta/(3*f*f))
    assert A(".04")*rho(A("1.95")) > A("5.52")*u
    assert (-A("1.91")**2/2).exp()<A(".162")


def route():
    # Crude total length and negligible outer seam.
    assert 4*pi*f*(36*u*u).exp()<6
    assert 144*6/(1-A("-1").exp()) + 22*pi*u < 1500
    assert 2*6/r < 13 and 22*pi < 70
    assert 10*u < A(".002") and 11*A(-60).exp() < A(".00001")*low**2
    assert (400*1500/low*(-A("10.95")**2/2).exp() +
            2*(1500/low)**2/low*(-A(".01")**2/(2*u*u)*r).exp()) < A(".001")*low**2
    # Weighted convolution square on a path or a side
    assert 11*u/(r.sqrt()*(1+r)) < A(".001")
    assert A(".1255") > 1/(2*(1+r)**2)
    assert 121*A(".1255")+A(".5")*121/(r*(1+r)**2)<31
    assert (f+A(".002")*(A(".002")**2/2).exp()*tail(-A(".002")))/r < A(".401")
    # Triangle rows
    assert (-(A(111)*u+121*u*u)).exp() > A(".988")
    assert A(".455")*A(".988")+A(".25")*(1-31*u*u)>2/A(3)
    assert A(".599")*31 < 19
    coef=3*A("1.162")*A("1.5")*A(".401")*f*f
    print("Endpoint cost",coef)
    assert coef + 20*u - A(".075") < A(".262")
    assert 200/A(11)*(A(".262")+24*A("1.561")**2*u) < A("4.88")
    assert 2*f*A("1.561")<A("1.25")
    L = support("4.88",".04",".07",".132","1.25")
    print("Regret and orientation",L,L+A("7.26")+A("1.836"))
    assert L < A("5.78")
    assert L+A("7.26")+A("1.836") < 14.9 and A("14.9")*u < eps
    assert (P-A(".045")-eps)/A(2).sqrt() > A(".39")


def prices():
    t = A(".019")
    k = 1/(2*f)
    assert (301*u).exp()*196/A(".29")*3/(2*pi)+A(-60).exp()/low < 350
    assert 2*(-(A("6.5")-11*u)**2/2).exp() < A("1e-7")*f
    assert A(2).sqrt()*(350*u+A(".4")*t) < 1/A(12)
    assert P+123*eps < A(".784")
    assert (9*t).exp()/2 < A(".60")
    err = 6*((350*u+A(".8")*t)*A(".64")*u+A(".16")*t*t)+A("1e-7")
    tail9 = k/low*(145*(-(9-t)**2/2).exp()+t*(9+1/A(9))*A("-40.5").exp())
    slope = (err+tail9+A(".60")*t*t*A(".79")+(9*t).exp()*A("5.51")*u)/t
    assert A(".784")+2*u*u+k*162*A(-60).exp()/low < A(".79")
    price = A(2).sqrt()*slope/((1+r)*A(".39")*k*r)
    print("Price coefficient", price)
    assert price < A(".093")


def centers():
    C, R = A(".063465"), A(".33")
    assert A(".0601")*(R*R/(2-A("1.2")*(u/r)**2)).exp() < C
    M = A("1.33338")
    assert 4/A(3)+A(".4")*u < M
    for v, goal in [(".5",".061"),(".6",".06104")]:
        v = A(v)
        d = 1-v*(u/r)**2
        B = M*v/d
        bound = B*(1-(-C/B).exp())
        print("Single charge cap", bound)
        assert bound < A(goal)
    assert A(".061")+A(".18")*f*R*u/r < A(".062")
    assert A(".2")*u < A(".0001")
    prices = bc.lines()
    assert phi(bc.quantile(A(1)/3)) < A(bc.radius)/bc.scale
    assert bc.charges(40,prices) > A(".06104")
    lo = 40
    for hi in [50,60,65,75,85,100,115,125,135,140,145]:
        margin = 2*bc.charges(hi,prices)-C*bc.packing(lo,2)
        print("Pair", lo,hi, margin)
        assert margin > 0
        lo = hi
    assert 3*A(".0327") > C*bc.packing(145,3)


def mass(R,b):
    w = b*(R+b/2)
    if b < A('.0115'):
        return A(0)  # two empty starting rows, begin testing at .012
    assert b > 110*u and w < A(".68") and R < 3 and b <= A(".2")
    q = A("1.5")*w
    start = (A("1.36")*b*(1-(-q).exp())/q-A(".0155")-
             A(".3")*pi.sqrt()*b*b*(w/2).exp())/(6*A(".42"))
    assert start > 0
    return start**2*rho(R)


def disks():
    old, old_eps = wd.mass, wd.eps
    try:
        wd.mass, wd.eps = mass, eps
        wd.strips()
        front()
    finally:
        wd.mass, wd.eps = old, old_eps


def front():
    assert A(".33")*r-3*u > A(".329")
    assert (3*u/A(".329")).asin() < A(".001")
    assert A(3).sqrt()/2-A(".001") > A(".865")
    assert A(".5")+A(".001") < A(".502")
    for j in range(600,1200,20):
        wd.test(A(j+20)/1000,A(".865")*j/1000,True)
    assert eps/(A(".865")*A("1.1")) < 1/A(6)
    assert A("1.2")*r-A("1.1") > A(".09")
    assert 8*u*u/A(".09")**4 < 5/A(648)
    x,y = A("1.05"),A(".77")
    wd.test((x*x+y*y).sqrt(),A(".866")*A("1.04")-y/2,False)
    for i in range(120):
        t,t2 = pi*i/240,pi*(i+1)/240
        k = x*t.sin()+y*t.cos()-A(".28")
        assert k > A(".4") and k < 2
        a = x+(t2.sin()-t.sin())/k
        b = y-(t.cos()-t2.cos())/k
        assert a*t2.sin()+b*t2.cos()-k > A(".278")
        assert x-t.sin()/k > 0
        wd.test((a*a+y*y).sqrt(),A(".866")*x-y/2,False)
        x,y = a,b
    assert A("2.076") < x < A("2.077") and A(".065") < y < A(".066")
    assert A("2.2")**2+A(".77")**2 < A("2.4")**2
    assert A("2.4")*(A(".010")+1-A(".010").cos()**3) < A(".025")
    assert 22*u+4*u*u < A(".0025")
    assert A(".25")*f-10000*u*u-2*A("-50").exp()/low > A(".093")
    print("Front tip",x,y)


def density():
    se.h, se.r = u, r
    assert (2*(1-(1-A(".0001")**2).sqrt())).sqrt() < u
    assert (A(".0001")).asin() < u
    assert 3*(A("1.5")-(-A(".432")**2/(1+r)).exp())*(1+u*u)/pi < A(".6")
    assert A(".331")-A("-4.5").exp() > 1/(2*pi*r)
    assert 1-A("-12.5").exp()-1/(2*pi) > A(".84")
    assert 2*(1/(2*f)-A("5.2")*A("-12.5").exp())/pi.sqrt() - 3/(2*f)*pi.sqrt()/600 > A("1.36")
    assert (A(24).sqrt()*A(-50).exp()).sqrt() < A(".00001")
    assert 2*(4*A(".0003")**2).exp() < 3
    assert 110*u < A(".012")
    assert A(".0003")*A(24).sqrt() < A(".0015")
    assert A(".0013").exp()*(f+1/A(60)+A(".0015")+A(".00001")) < A(".42")
    for R,b,l,v,n,goal in [("3.61",".055",".81","1.23",110,".047"),
                           (".6",".017",".989","1.011",90,".05")]:
        R,b,l,v,goal = map(A,[R,b,l,v,goal])
        z = b+5*u/2
        assert (-(R*z+z*z/2)/r).exp() > l
        assert ((R*b+u*u*R*R)/r).exp() < v
        assert R*u/(2*r) < A(".0003")
        for c in [A(".84"),A("1.36")]:
            k=(l*c-A(".6")*v*b*pi.sqrt())/(3*v*A(".42"))
            if c < 1:
                assert (n-50)*k > 20
            else:
                print("Area coefficient", (k*(1-n*u/b)/2)**2)
                assert (k*(1-n*u/b)/2)**2 > goal
    assert (4*3*u+10*u*u)/r < A(".0013")
    assert A("1.36")*(-A("1.5")*A(".68")-A(".0013")).exp() > A(".6")*A(".2")*pi.sqrt()*A(".34").exp()
    assert 4*u/(2*r) < A(".0003")
    assert A("1.36")*(110*u+A(".0013")*A(".2")) < A(".0155")


def cubic():
    assert 123*15 < 1850 and eps < 15*u
    assert A("14.9")*u < eps
    assert (220+100*u/r)/r.sqrt() < 221
    # (1/r_actual - 1) / h^2 <= 1/[r(1+r)].
    assert 1/(2*r*(1+r)**2) < A(".126")
    assert ((1+1/r)/(2*(1+r)**2)-1/A(4))/u**2 < 1
    assert 1/(r*(1+r)) < A(".501")
    assert (10*A(".33")*u/r.sqrt()).exp()/r.sqrt() < A("1.001")
    assert A("1.001")/(4*f) < A(".63")
    assert 3*f**3/r-A(".075") < A(".116")
    assert pi.sqrt()/(1+r) < A(".887")
    assert A(".33")**2/(2*(1+r)**2) < A(".014")
    assert (1/A(2)-A(".33")**2/8)*(3*f**3-A(".116")) > A(".036")
    assert 3*f**3*A(".63")/r + A(".116")*A(".887") < A(".224")
    assert 3*f**3*A(".501")+A(".116")*A(".014")+A(".224")**2/(4*A(".036")) < A(".45")
    loss = (1+u*u/4)*((A(".25")+u*u)*(1850+221*A(".6"))+P*u)+P*u/16
    assert loss+A(".45")+(12*A(-60).exp()+2*tail(A(10)))/low**3 < 500
    assert (200*A(500)/11+A(".001"))*u < A(".94")
    assert A(".94")*u*u < A("3.45e-6") and A("1.2")*A(".94") < A("1.13")
    assert 2*u*u+A("1e-19") < A("5.2e-8") and A("1.13")*u*u < A("4.21e-8")
    b, start = A(".017"), 90*u
    assert A(".05")*rho(A(".617"))*b*b*(A(".024")-b+(b-start)/3) > A("1.13")*u*u
    for R, d in [('2', '.08'), ('3', '.39'), ('3.61', '1.44')]:
        R, d, b = A(R), A(d), A('.055')
        assert A(".047")*b*b*(d-b)*rho(R+b) > A("1.13")*u*u
    se.entrance()
    se.p = A(".0017")  # AA gives .00162 before the return test.
    se.arms()
    se.p = A(".002")
    se.signed()  # Final diagonal inequalities. Use AA for the centroid bound.
    assert 3*f/4*u*u*(-1/(8*u*u)).exp() < A("1e-10")*A("2e-13")
    for v, extra, cap in [("45",10,56), ("132",0,135), ("670",0,685)]:
        assert (1+u*u/4)*(A("1.004")*A(v)+extra) < cap
    assert (1+u*u/4)*A(".004")*A("5.3")+2*u*u.sqrt()+u*u < A(".085")
    assert (1+u*u/4)*A(".024")+u*u+A("1e-10") < A(".025")
    assert A(".32")*A(".025") < A(".009")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for test in (perimeter, spread, route, prices, centers, density, disks, cubic):
        test()
    print("Three principal paths passed through h = 0.0001")
