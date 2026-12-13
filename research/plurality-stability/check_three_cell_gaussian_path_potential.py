"""Arb checks for Gaussian windows, angular moments and the two sector tests."""
from flint import arb as A, ctx
import check_three_cell_slack_packing as sp
from check_three_cell_slack_packing import bc, se, f, P, pi, phi, tail, rho

ctx.prec = 176
u, low = A("1.75e-5"), A("1.43e-5")
r = 1-u*u
eta, B = A(".06"), A(".47")


def angular():
    third = 1/A(3)
    x, y = P, 3/(2*pi)
    V = A("1.009")
    assert (B**2).sinh() < V*B**2
    a, b = 2*third-x*x/V, 2*third-2*y*y
    k = ((B**2).exp()-1-B**2).sqrt()/(A(2).sqrt()*B**2)
    assert y/x > B*k*(b/a).sqrt()
    assert x/y > 2*B*k*(a/b).sqrt()
    assert 2*x*y < A(".572")
    assert 2*k*(a*b).sqrt() < A(".27")
    assert 2*f < A(".79789") and f/2 < A(".2")
    assert 1+2*(-8*A(".008")**2).exp()*(1+A(".1")/f) > A("3.49")
    print("Angular coefficients", 2*x*y, 2*k*(a*b).sqrt())


def paths(U, a, b, goal, network):
    R = 1-U*U
    c = 1-eta
    assert 1/A(3)-A(".4")*U > a
    assert a > A(".79789")*b and b < B
    assert A(".79789")-A(".572") > A(".27")*B
    assert a-A(".572")*B-A(".27")*B*B > 0 and 2*c*B < 1

    def moment(j, z=B):
        return z**(j+1)/(j+1)-c*z**(j+3)/(j+3)

    I = a*moment(1)-A(".572")*moment(2)-A(".27")*moment(3)
    H = 2*c*(a*moment(2)-A(".572")*moment(3)-A(".27")*moment(4)
             -a*moment(2,b)+A(".79789")*moment(3,b))
    assert 0 < H < I
    weight = (1-eta**2)*(-A("11.1")*U*B-U**2*B**2/2).exp()
    K = worst = A(0)
    for i in range(1,1001):
        q = A(i)/1000
        v = (1/A(3)+U/4+A(".2")*q).min(A(".5"))
        j = bc.quantile(v)
        K += (I-H*q)*(-c*q*q+j*j/2).exp()*weight/1000
        if i == 399:
            assert f < q
            Z = 4*pi*A(".0601")*q*(36*U**2).exp()/(3*R**2*K)
            print("Junction cap", Z)
            assert Z < goal
            if not network:
                return
        if 130 < i <= 700:
            t = 2*A(i-1)/1000
            mean = (f-phi(t)+t*tail(t))/t
            worst = worst.max(A("1.002")*(A(".045")+mean)*q/K)
        if i == 700:
            t = A("1.35")
            end = f-(t*tail(t)+f-phi(t))/2+t*A(".045")
            worst = worst.max(A("1.002")*end/K)
            print("Longer path coefficient", worst)
            assert worst < 37
            return


def short():
    q, R = A(".13"), A("11.1")
    assert A(".2")*u < A(".0001") and 3*r*r > A("2.42")
    assert f*R*u/r/A(2).sqrt() < A(".0066")
    D = 2*phi(A(1))*q
    V = A(".060812")-A("1.187")*(A(".322")*D+D**2)
    assert 4/A(3)+A(".4")*u < A("1.34")
    loss = A(".67")*A("-6.25").exp()
    assert (1-eta)/r < 1
    t = A("2.5")*u/r
    gain = (1-eta**2)*(V-loss)*(-R*t-t*t/2-5*q-q*q).exp()
    print("Short path charge", gain)
    assert 37*gain > A("1.002")*A(".545")


def perimeter():
    z = A(".431")
    assert tail(z) < 1/A(3)-A(".20")*u-11*f*u/(1+r)
    assert A(".5")+A(".30")*u+11*f*u/(1+r) < 1-tail(z)
    assert (phi(z)-11*A(-50).exp())/(2*f) > A(".455")
    assert (111*u).exp() < A("1.002")
    assert 3*(A("1.5")-(-z*z/(1+r)).exp())/(2*pi*r) < A(".30")
    assert (-3/(2*pi**2)+3/(2*pi*A(".75").sqrt())*
            (A(".25")-(r/2).asin()/(2*pi)))/(2*f) < -A(".075")
    loss = 1900*u+A("1e-20")/low
    debit = 2*f*A(".0601")*37*(36*u*u).exp()/r**2
    assert (P*loss-A(".075")+debit)/(1-u*loss) < A("1.72")
    assert (240*u).exp() < A("1.01") and f*(-(1+12*u)**2/2).exp() > A(".2")
    assert 11*A("-60.5").exp() < A(".001")*low**2
    assert A("1.721")+6*16*u < A("2.17")
    assert 100*A("1.721")/3+800*16*u+A("1.7")*131*u < 58
    assert 58*u < A("72.3")*A("1.44e-5")
    assert (A("1.245")*58+131*u+A("1.721"))*u < A(".00130")


def rounding():
    U = A("1e-6")
    assert A("5.51")+12*A(".64") < A("13.2")
    assert (P+A("13.2")*U)/12 < A(".05")
    assert A(2).sqrt()*A(".05") < 1/A(12)
    assert A("13.2")/(12-6*A(".05")) < A("1.14")
    assert (11+1/A(11))*A("-60.5").exp() < A(".01e-9")
    assert 11*A("1.14")+A(".01") < 13
    assert 800*A("1.14")*U+A("1.7")*11 < 400
    assert 441*U < A("72.3")*A("1.44e-5")
    assert (441*A("1.245")+13+A("13.2"))*U < A(".0006")
    assert (A("1e-6")-A("1e-6")**3/6) > A("1e-8")


def pressure(U, lo, eps, network):
    R = 1-U*U
    t = A(".0069") if network else A(".0005")
    k = 1/(2*f)
    assert (301*U).exp()*625/A(".29")*3/(2*pi) < 1100
    assert 2*(-(12-11*U)**2/2).exp() < A("1e-24")*f
    assert 1101*U+A(".4")*t < A(".023") and A(2).sqrt()*A(".023") < 1/A(12)
    if network:
        assert (10/A(3)).sqrt()+121*eps < 2
        assert A(8).sqrt()+121*eps+121*(A("1.721")*U+6*(11*U*U)**2) < A("3.01")
        assert 2+2*U*U*A(".6")+k*162*11*U < A("2.04")
        assert (9*t).exp()/2 < A(".54")
        cost = A(".54")*A("2.04")
    else:
        assert 81*(9*t).exp()/2 < 41
        cost = 41*P
    err = 6*((1101*U+A(".8")*t)*A(".64")*U+A(".16")*t*t)+A("1e-24")
    tail9 = k/lo*(145*(-(9-t)**2/2).exp()+t*(9+1/A(9))*A("-40.5").exp())
    slope = (err+tail9+cost*t*t+(9*t).exp()*A("5.51")*U)/t
    price = A(2).sqrt()*slope/((1+R)*A(".39")*k*R)
    print("Price span coefficient", price)
    assert price < A(".045")

def sectors(U, lo, eps, removed, width, network):
    R = 1-U*U
    pressure(U,lo,eps,network)
    sp.u, sp.r, sp.eps, sp.low = U, R, eps, lo
    se.h, se.r = U,R
    se.density()
    sp.centers()
    for b,l,v,n,goal in [(".055",".81","1.23",260,".075"),
                          (".011",".99","1.01",245,".10")]:
        b,l,v,goal = map(A,[b,l,v,goal])
        if n == 245:
            assert (-(A(".6")*(b+5*U/2)+(b+5*U/2)**2/2)/R).exp() > l
            assert ((A(".6")*b+U*U*A(".36"))/R).exp() < v
        for c in [A(".84"),A("1.36")]:
            k=(l*c-A(".6")*v*b*pi.sqrt())/(3*v*A(".411"))
            if c < 1:
                assert (n-200)*k > 20
            else:
                assert (k*(1-n*U/b)/2)**2 > goal
    assert (4*3*U+10*U*U)/R < A(".00022")
    assert A(".00022").exp()*(f+A(".011")) < A(".411")
    assert A("1.36")*(260*U+A(".00022")*A(".2")) < width
    assert 4*3*U/(2*R) < A(".00011")
    assert A(".00011")*A(24).sqrt() < A(".0009")

    def seed(radius,b):
        w = b*(radius+b/2)
        assert b > 260*U and w < A(".68") and radius < 3 and b <= A(".2")
        q = A("1.5")*w
        start = (A("1.36")*b*(1-(-q).exp())/q-width-
                 A(".3")*pi.sqrt()*b*b*(w/2).exp())/(6*A(".411"))
        assert start > 0
        area = (start**2-removed/rho(radius))*(-radius*b).exp()
        assert area > 0
        return area

    sp.seed = seed
    sp.geometry()
    sp.front()


def signed():
    se.entrance()
    se.arms()
    se.signed()
    for R, d in [('2', '.08'), ('3', '.39'), ('3.61', '1.44')]:
        R, d, b = A(R), A(d), A('.055')
        assert A(".075")*b*b*(d-b)*rho(R+b) > A("4.21e-8")

    assert 1/(2*(1+r)**2) < A(".126")
    assert 220*u+100*u*u < A(".004")
    assert (A("3.01")+A(".004")*A(".6"))*A(".252") < A(".76")
    assert (A(".33")*10*u).exp() < 1+A("3.31")*u
    assert (A("3.3")+u*A(".33")**2/2)/(1+r) < A("1.66")
    assert 3*f**3/r-A(".075") < A(".116")
    debit = A(".76")+A("3.31")*3*f**3+A("1.66")*A(".116")
    assert debit+2*phi(A(10))/10/low**2+A("1e-21")/low < A("1.6")
    assert 100*A("1.601")/3+800*121*u*u+A("1.7")*12*A("-60.5").exp()/low**2 < 54
    assert 102*u < 100/A(3)
    assert 54*u*u < A("3.45e-6") and A("1.2")*54 < 65
    assert (65+2)*u*u+A("1e-19") < A("5.2e-8")
    assert A(".10")*rho(A(".611"))*A(".013")*A(".011")**2 > 65*u*u
    assert 14*20*u < A(".2")
    assert 3*f/4*u*u*(-1/(8*u*u)).exp() < A("1e-10")*A("2e-13")
    for v, extra, cap in [("45",10,56), ("132",0,135), ("670",0,685)]:
        assert (1+u*u/4)*(A("1.004")*A(v)+extra) < cap
    assert (1+u*u/4)*A(".004")*A("5.3")+2*u*u.sqrt()+u*u < A(".085")
    assert (1+u*u/4)*A(".024")+u*u+A("1e-10") < A(".025")
    assert A(".32")*A(".025") < A(".009")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    angular()
    paths(A(".008"),A(".33013"),A(".413"),A("21.8"),False)
    paths(u,A(".33332"),A(".417"),A("20.3"),True)
    short()
    perimeter()
    rounding()
    sectors(A("1e-6"),A("9.99e-10"),A(".0006"),A("1.14e-6"),A(".00042"),False)
    sectors(u,low,A(".00130"),11*u*u,A(".0063"),True)
    signed()
    print("Gaussian paths and signed comparison through theta = 1.75e-5")
