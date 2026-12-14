"""Directed bounds for the conditional means of the three interface normals."""
from flint import arb as A, ctx
import check_three_cell_nested_winner_disks as wd
from check_three_cell_nested_winner_disks import gp, se, f, P, pi, phi, tail, rho

ctx.prec = 176
a = A(".11")


def variation():
    p = P+a*P**2/2
    q = (p/12).sqrt()
    assert phi(A(".431")) > A(".3635") and tail(A(".431")) < 1/A(3)
    assert 1/A(3)-(2/A(3)).sqrt()*q > tail(A("1.1")) and phi(A("1.1")) > 1/A(5)
    assert ((p-3*A(".3635")/2)/(12-A("1.25"))).sqrt() < 1/A(12)
    assert A(3)/(4*pi.sqrt())-A(".685")/8 > 1/A(3)
    assert A(2).sqrt()*2*phi(A(1)) < A(".685")
    assert 9*P/2 < 3
    q = (a*P**2/18).sqrt()
    assert 1/A(3)-(2/A(3)).sqrt()*q > A(".29") > tail(A(".6"))
    assert 1/A(3)+(2/A(3)).sqrt()*q < A(".38") and phi(A(".6")) > A(".25")
    assert tail(A(".72")) < A(".24") and tail(A(".32")) < A(".38") and phi(A(".72"))+phi(A(".32")) > p
    assert P*A(7).sqrt() < A("1.6") and A(".432")*A("1.5").sqrt() < A(".53")
    assert P-3*q*q > A(".59")
    # P*d <= 2*t-3I + .53q-20q^2. Use P<=t-12q^2.
    assert 2*p-3*A(".3635")+A(".53")**2/68 < A(".25")*p
    k = p+24*q*A(".685")+a*A("1.6")
    assert 2*k*a < 1 and a*p/(1-2*k*a) < A(".105")
    assert 3*(P+p)*a < 18


def matrices():
    p = P+a*P**2/2
    # t = sqrt(R) in [0,1.04], d in [0,min(t,.25)].
    # Subdivide only boxes failing a first enclosure.
    def check(x, t, y, d, depth):
        if y > t:
            return []
        d = d.min(t)
        delta = (p*p*(t*t-y*y).max(0)/(1-3*(P+p)*a/18)).min(P*P)
        q = (a*delta/18).sqrt()
        m = P+a*delta/2
        if y*m > 2*m-3*A(".3635")+A(".53")**2/68:
            return []
        K = m+24*q*A(".685")+a*A("1.6")
        F = a*m/(1-2*a*K)
        c = (1-d)/2-d*d
        D = 1+2*y*y/(1+y)
        b = d/(1-d)
        assert 2*t*F.sqrt()/(1-2*d).sqrt() < 1
        H = (2/(1-d)).min(2*(1+d*d-x*x).max(0)/(1-d)**2)
        J = ((F/D).sqrt()+t*F*b)/c
        if (1+d)*t*J < 1:
            H = H.min(1/(1-(1+d)*t*J))
        ratio = (1+d*d)*F*H + (1-y*y)*H*J*(A(1) if x == 0 else (d/x).min(A(1)))
        if ratio < A(".98"):
            return [ratio]
        assert depth < 16,(x,t,y,d,ratio)
        z,w = (x+t)/2,(y+d)/2
        return sum((check(i,j,k,l,depth+1) for i,j in [(x,z),(z,t)]
                    for k,l in [(y,w),(w,d)]), [])
    caps = check(A(0),A("1.04"),A(0),A(".25"),0)
    print("Matrix boxes",len(caps),"largest bound",max(caps))

u, low = A(".00004"), A(".0000174")
r = 1-u*u
eps = A(".00172")


def entry():
    gp.angular()
    gp.paths(u, A(".33331"), A(".417"), A("20.4"), True)
    gp.u, gp.r = u, r
    gp.short()
    assert (111*u).exp() < A("1.005")
    assert A("37")*A("1.005") < A("37.12")*A("1.002")
    z = A(".431")
    assert tail(z) < 1/A(3)-A(".20")*u-11*f*u/(1+r)
    assert A(".5")+A(".30")*u+11*f*u/(1+r) < 1-tail(z)
    assert (phi(z)-11*A(-50).exp())/(2*f) > A(".455")
    assert 3*(A("1.5")-(-z*z/(1+r)).exp())/(2*pi*r) < A(".30")
    assert (-3/(2*pi**2)+3/(2*pi*A(".75").sqrt())*
            (A(".25")-(r/2).asin()/(2*pi)))/(2*f) < -A(".075")
    loss = 1900*u+A("1e-20")/low
    debit = 2*f*A(".0601")*A("37.12")*(36*u*u).exp()/r**2
    assert (P*loss-A(".075")+debit)/(1-u*loss) < A("1.76")
    assert 11*A(-60).exp() < A(".001")*low**2
    assert 2*A("1.761")/a+A(".001") < A("32.1")
    D = A("32.1")*u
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
    assert (A("32.1")*A("1.21")+A("1.762"))*u < eps


def prices():
    t = A(".012")
    k = 1/(2*f)
    assert (301*u).exp()*196/A(".29")*3/(2*pi)+A(-60).exp()/low < 350
    assert 2*(-(A("6.5")-11*u)**2/2).exp() < A("1e-7")*f
    assert A(2).sqrt()*(350*u+A(".4")*t) < 1/A(12)
    assert (10/A(3)).sqrt()+121*eps < A("2.04")
    assert A(8).sqrt()+121*eps < A("3.05")
    assert (9*t).exp()/2 < A(".56")
    err = 6*((350*u+A(".8")*t)*A(".64")*u+A(".16")*t*t)+A("1e-7")
    tail9 = k/low*(145*(-(9-t)**2/2).exp()+t*(9+1/A(9))*A("-40.5").exp())
    slope = (err+tail9+A(".56")*t*t*A("2.05")+(9*t).exp()*A("5.51")*u)/t
    assert A("2.04")+2*u*u+k*162*A(-60).exp()/low < A("2.05")
    price = A(2).sqrt()*slope/((1+r)*A(".39")*k*r)
    print("Price coefficient", price)
    assert price < A(".069")


def density():
    gp.sp.u, gp.sp.r = u, r
    gp.sp.centers()
    se.h, se.r = u, r
    assert A("3.61")*u/(2*r) < A(".0001")
    se.density()
    # Sharper outward radial displacement on |x|>=70, |z|<=10.
    assert (A(24).sqrt()*A(-50).exp()).sqrt() < A(".00001")
    assert 2*(4*A(".0003")**2).exp() < 3
    assert 145*u < A(".01")
    # The WD disk integrator uses only the formula for mass, with the
    # same subtraction .0084 and a redundant guard on the test radius.
    wd.eps = eps
    assert A(".0003")*A(24).sqrt() < A(".0015")
    assert A(".0005").exp()*(f+1/A(120)+A(".0015")+A(".00001")) < A(".411")
    for b,l,v,n,goal in [(".055",".81","1.23",145,".066"),
                          (".017",".989","1.011",125,".12")]:
        b,l,v,goal = map(A,[b,l,v,goal])
        if n == 125:
            assert (-(A(".6")*(b+5*u/2)+(b+5*u/2)**2/2)/r).exp() > l
            assert ((A(".6")*b+u*u*A(".36"))/r).exp() < v
        for c in [A(".84"),A("1.36")]:
            k=(l*c-A(".6")*v*b*pi.sqrt())/(3*v*A(".411"))
            if c < 1:
                assert (n-80)*k > 20
            else:
                assert (k*(1-n*u/b)/2)**2 > goal, (b,(k*(1-n*u/b)/2)**2)
    assert (4*3*u+10*u*u)/r < A(".0005")
    assert A("1.36")*(-A("1.5")*A(".68")-A(".0005")).exp() > A(".6")*A(".2")*pi.sqrt()*A(".34").exp()
    assert 4*3*u/(2*r) < A(".0003")
    assert A("1.36")*(145*u+A(".0005")*A(".2")) < A(".0084")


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
    x,y = A("1.05"),A(".72")
    wd.test((x*x+y*y).sqrt(),A(".866")*A("1.04")-y/2,False)
    for i in range(120):
        t,t2 = pi*i/240,pi*(i+1)/240
        k = x*t.sin()+y*t.cos()-A(".207")
        assert k > A(".5") and k < 2
        a = x+(t2.sin()-t.sin())/k
        b = y-(t.cos()-t2.cos())/k
        assert a*t2.sin()+b*t2.cos()-k > A(".205")
        assert x-t.sin()/k > 0
        wd.test((a*a+y*y).sqrt(),A(".866")*x-y/2,False)
        x,y = a,b
    assert A("2.048") < x < A("2.049") and A(".030") < y < A(".031")
    assert A("2.05")**2+A(".72")**2 < A("2.2")**2
    assert A("2.2")*(A(".010")+1-A(".010").cos()**3) < A(".023")
    assert 22*u+4*u*u < A(".001")
    assert A(".179")*f-10000*u*u-2*A("-50").exp()/low > A(".069")
    print("Front tip",x,y)


def rigidity():
    assert 1/(2*(1+r)**2) < A(".1255")
    assert 220*u+100*u*u < A(".010")
    assert (A("3.05")+A(".010")*A(".6"))*A(".251") < A(".77")
    assert (A(".33")*10*u).exp() < 1+A("3.31")*u
    assert A(".331")/(4*f) < A(".21")
    assert (A("3.3")+u*A(".33")**2/2)/(1+r) < A("1.66")
    assert 3*f**3/r-A(".075") < A(".116")
    debit = A(".77")+A(".21")*3*f**3+A("1.66")*A(".116")
    assert debit+2*phi(A(10))/10/low**2+A("1e-21")/low < A("1.005")
    assert 2*A("1.006")/a+A(".001") < 19
    assert 19*u*u < A("3.45e-6") and A("1.2")*19 < 23
    assert 25*u*u+A("1e-19") < A("5.2e-8") and 23*u*u < A("4.21e-8")
    b, start = A(".017"), 125*u
    assert A(".12")*rho(A(".617"))*b*b*(A(".024")-b+(b-start)/3) > 23*u*u
    for R, d in [('2', '.08'), ('3', '.39'), ('3.61', '1.44')]:
        R, d, b = A(R), A(d), A('.055')
        assert A(".066")*b*b*(d-b)*rho(R+b) > A("4.21e-8")
    se.entrance()
    se.p = A(".0019")  # AA gives .00162 before the return test.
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
    for check in [variation, matrices, entry, prices, density, wd.strips, front, rigidity]:
        check()
    print("Conditional normal means through theta =",u)
