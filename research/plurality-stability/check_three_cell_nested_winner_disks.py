"""Directed bounds for the winner localization test with nested disks."""
from flint import arb as A, ctx
import check_three_cell_gaussian_path_potential as gp
from check_three_cell_slack_packing import bc, se, f, P, pi, phi, tail, rho

ctx.prec = 176
u, low = A(".0000235"), A(".0000174")
r = 1-u*u
eps = A(".00172")


def entry():
    gp.angular()
    gp.paths(u, A(".33332"), A(".417"), A("20.4"), True)
    gp.u, gp.r = u,r
    gp.short()
    assert (111*u).exp() < A("1.003")
    assert A("37")*A("1.003") < A("37.04")*A("1.002")
    z = A(".431")
    assert tail(z) < 1/A(3)-A(".20")*u-11*f*u/(1+r)
    assert A(".5")+A(".30")*u+11*f*u/(1+r) < 1-tail(z)
    assert (phi(z)-11*A(-50).exp())/(2*f) > A(".455")
    assert 3*(A("1.5")-(-z*z/(1+r)).exp())/(2*pi*r) < A(".30")
    assert (-3/(2*pi**2)+3/(2*pi*A(".75").sqrt())*
            (A(".25")-(r/2).asin()/(2*pi)))/(2*f) < -A(".075")
    loss = 1900*u+A("1e-20")/low
    debit = 2*f*A(".0601")*A("37.04")*(36*u*u).exp()/r**2
    assert (P*loss-A(".075")+debit)/(1-u*loss) < A("1.73")
    assert 11*A(-60).exp() < A(".001")*low**2
    assert 100*A("1.731")/3+A(".001") < 58
    D = 58*u
    x2 = 4*(1+A(2).sqrt())**2*(1-(1-D/P**2).sqrt())
    assert P*((1-(1-x2).sqrt())/2).sqrt() < A(".065")
    assert 2*P-14*D > A("1.177")
    # Integrate the increasing support Hessian majorant twice.
    top = A(".11")
    total = A(0)
    for i in range(1,11):
        t = i*top/10
        k = 1-t
        v = 2*f*t/k
        H = P/k*((1-2/pi)/(2*k*k)+2*v*v+v*f*(v/k+2*f+v)**2)
        total += (21-2*i)*H/100
    print("Integrated support Hessian",total)
    assert total < A(".14")
    for y in (top/4,A(".065")):
        assert A("1.177")*(top*y-A(".07")*top**2)-y*y > D
    assert 1/(A("1.177")-1/(4-8*A(".14"))) < A("1.21")
    assert (P-A("1.21")*D-top/4)/A(2).sqrt() > A(".39")
    assert (58*A("1.21")+A("1.732"))*u < eps


def prices():
    t = A(".008")
    k = 1/(2*f)
    assert (301*u).exp()*196/A(".29")*3/(2*pi)+A(-60).exp()/low < 350
    assert 2*(-(A("6.5")-11*u)**2/2).exp() < A("1e-7")*f
    assert A(2).sqrt()*(350*u+A(".4")*t) < 1/A(12)
    assert (10/A(3)).sqrt()+121*eps < A("2.04")
    assert A(8).sqrt()+121*eps < A("3.05")
    assert (9*t).exp()/2 < A(".54")
    err = 6*((350*u+A(".8")*t)*A(".64")*u+A(".16")*t*t)+A("1e-7")
    tail9 = k/low*(145*(-(9-t)**2/2).exp()+t*(9+1/A(9))*A("-40.5").exp())
    slope = (err+tail9+A(".54")*t*t*A("2.05")+(9*t).exp()*A("5.51")*u)/t
    assert A("2.04")+2*u*u+k*162*A(-60).exp()/low < A("2.05")
    price = A(2).sqrt()*slope/((1+r)*A(".39")*k*r)
    print("Price coefficient", price)
    assert price < A(".051")


def density():
    gp.sp.u, gp.sp.r = u,r
    gp.sp.centers()
    se.h, se.r = u,r
    se.density()
    for b,l,v,n,goal in [(".055",".81","1.23",260,".066"),
                          (".014",".99","1.01",245,".09")]:
        b,l,v,goal = map(A,[b,l,v,goal])
        if n == 245:
            assert (-(A(".6")*(b+5*u/2)+(b+5*u/2)**2/2)/r).exp() > l
            assert ((A(".6")*b+u*u*A(".36"))/r).exp() < v
        for c in [A(".84"),A("1.36")]:
            k=(l*c-A(".6")*v*b*pi.sqrt())/(3*v*A(".411"))
            if c < 1:
                assert (n-200)*k > 20
            else:
                assert (k*(1-n*u/b)/2)**2 > goal, (b,(k*(1-n*u/b)/2)**2)
    assert (4*3*u+10*u*u)/r < A(".0003")
    assert A(".0003").exp()*(f+A(".011")) < A(".411")
    assert A("1.36")*(260*u+A(".0003")*A(".2")) < A(".0084")
    assert 4*3*u/(2*r) < A(".00015")
    assert A(".00015")*A(24).sqrt() < A(".0009")


def mass(R,b):
    w = b*(R+b/2)
    assert b > 260*u and w < A(".68") and R < 3 and b <= A(".2")
    q = A("1.5")*w
    start = (A("1.36")*b*(1-(-q).exp())/q-A(".0084")-
             A(".3")*pi.sqrt()*b*b*(w/2).exp())/(6*A(".411"))
    assert start > 0
    return start**2*rho(R)


def strips():
    # The first disk with a full vertical trace. Each row handles one shell.
    for lo,hi in [(329,332),(332,340),(340,360),(360,400),(400,460),
                  (460,520),(520,600)]:
        R, d = A(hi)/1000, A(".865")*lo/1000
        charge = A(0)
        worst = A(1)
        for j in range(10,161):
            b = A(j)/1000
            D = d-b
            V = mass(R,b)
            assert V*D < eps
            y = (2*D-A(".04")-160*charge).max(A(".085")).min(A(".56"))
            a = cost = C = peak = A(0)
            for i in range(300,0,-1):
                q = rho(A(".502")*R+b+A(i)/100)*(-D*D/2).exp()
                slope = y*(-A(i)/100).exp()
                a += slope*q/100
                peak = peak.max(a/q)
                cost += q*(1-(1-(a/q)**2).sqrt())/100
                C += slope**2*q/100
            assert peak < A(".5")
            margin = a*D-cost+(1-peak**2).sqrt()*charge-eps-(2*C*(eps-V*D)).sqrt()
            assert margin > 0, (lo,j,y,margin)
            worst = worst.min(margin)
            charge = V/(2*b)
            if charge > eps:
                break
        assert charge > eps,(lo,charge)
        print("Strip", lo,j,worst)


def disk(R,d,b,one):
    # Joint bound for the score depth and the density at the same displacement.
    def weight(t):
        if t >= d:
            return A(0)
        c = (t/d).atanh()
        return (d*d-t*t).sqrt()*rho(R)*(-t*t/2-((c-d*t)**2+(R*R-d*d)*t*t).sqrt()).exp()

    v = (mass(R,b)/rho(R)*(-R*b).exp()).sqrt()
    stop = d.min(A("1.3"))
    assert b < stop
    cost = A(0)
    denom = 1+A(3).sqrt() if one else A(2)
    factor = A(1) if one else A(".5")
    values = []
    for i in range(201):
        z = b+i*(stop-b)/200
        values.append([v*v, A(0) if i == 200 else weight(z)])
        if i < 200:
            v += ((pi.sqrt()-factor*eps/rho(R+z+(stop-b)/200)/v)/denom).max(0)*(stop-b)/200
    floor = A(0)
    for area,w in reversed(values):
        cost += area*(w-floor).max(0)
        floor = floor.max(w)
    return cost


def test(R,d,one):
    for j in (65,80,100,120,150,180,50):
        if disk(R,d,A(j)/1000,one) > eps:
            return
    raise AssertionError((R,d,one))


def front():
    assert A(".33")*r-3*u > A(".329")
    assert (3*u/A(".329")).asin() < A(".001")
    assert A(3).sqrt()/2-A(".001") > A(".865")
    assert A(".5")+A(".001") < A(".502")
    for j in range(600,1200,20):
        test(A(j+20)/1000,A(".865")*j/1000,True)
    assert eps/(A(".865")*A("1.1")) < 1/A(6)
    assert A("1.2")*r-A("1.1") > A(".09")
    assert 8*u*u/A(".09")**4 < 5/A(648)
    x,y = A("1.05"),A(".72")
    test((x*x+y*y).sqrt(),A(".866")*A("1.04")-y/2,False)
    for i in range(120):
        t,t2 = pi*i/240,pi*(i+1)/240
        k = x*t.sin()+y*t.cos()-A(".155")
        assert k > A(".5") and k < 2
        a = x+(t2.sin()-t.sin())/k
        b = y-(t.cos()-t2.cos())/k
        assert a*t2.sin()+b*t2.cos()-k > A(".153")
        assert x-t.sin()/k > 0
        test((a*a+y*y).sqrt(),A(".866")*x-y/2,False)
        x,y = a,b
    assert A("2.00") < x < A("2.01") and A(".044") < y < A(".045")
    assert A("2.01")**2+A(".72")**2 < A("2.2")**2
    assert A("2.2")*(A(".006")+1-A(".006").cos()**3) < A(".015")
    assert 22*u+4*u*u < A(".0006")
    assert A(".135")*f-10000*u*u-2*A("-50").exp()/low > A(".051")
    print("Front tip",x,y)


def rigidity():
    assert 1/(2*(1+r)**2) < A(".126")
    assert 220*u+100*u*u < A(".006")
    assert (A("3.05")+A(".006")*A(".6"))*A(".252") < A(".77")
    assert (A(".33")*10*u).exp() < 1+A("3.31")*u
    assert A(".331")/(4*f) < A(".21")
    assert (A("3.3")+u*A(".33")**2/2)/(1+r) < A("1.66")
    assert 3*f**3/r-A(".075") < A(".116")
    debit = A(".77")+A(".21")*3*f**3+A("1.66")*A(".116")
    assert debit+2*phi(A(10))/10/low**2+A("1e-21")/low < A("1.005")
    assert 100*A("1.006")/3+A(".001") < 34
    assert 34*u*u < A("3.45e-6") and A("1.2")*34 < 41
    assert 43*u*u+A("1e-19") < A("5.2e-8") and 41*u*u < A("4.21e-8")
    assert A(".09")*rho(A(".614"))*A(".010")*A(".014")**2 > 41*u*u
    for R, d in [('2', '.08'), ('3', '.39'), ('3.61', '1.44')]:
        R, d, b = A(R), A(d), A('.055')
        assert A(".066")*b*b*(d-b)*rho(R+b) > A("4.21e-8")
    se.entrance()
    se.p = A(".0019")  # AA gives .00162 before the return test.
    se.arms()
    se.p = A(".002")
    se.signed()
    assert 3*f/4*u*u*(-1/(8*u*u)).exp() < A("1e-10")*A("2e-13")
    for v, extra, cap in [("45",10,56), ("132",0,135), ("670",0,685)]:
        assert (1+u*u/4)*(A("1.004")*A(v)+extra) < cap
    assert (1+u*u/4)*A(".004")*A("5.3")+2*u*u.sqrt()+u*u < A(".085")
    assert (1+u*u/4)*A(".024")+u*u+A("1e-10") < A(".025")
    assert A(".32")*A(".025") < A(".009")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for check in [entry, prices, density, strips, front, rigidity]:
        check()
    print("Nested winner disks through theta =",u)
