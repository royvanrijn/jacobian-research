"""Directed numerical estimates for the three principal faces and their escape."""
from flint import arb as A, ctx
import check_three_cell_balanced_centers as bc
import check_three_cell_network_interactions as ni

ctx.prec = 176
pi, f, P = ni.pi, ni.f, ni.P
phi, tail, rho = ni.phi, ni.tail, ni.density
u, low = A(".0001"), A(".0000174")
r = 1-u*u
delta, deleted, E = A(".00026"), A(".000262"), A(".00108")


def perimeter():
    z, c = A(".432"), A(".045")
    assert tail(z) < 1/A(3)-A(".20")*u-11*f*u/(1+r)
    assert A(".5")+A(".30")*u+11*f*u/(1+r) < 1-tail(z)
    assert (phi(z)-11*A(-50).exp())/(2*f) > A(".5")-c
    assert (111*u).exp() < A("1.012")
    assert 1/A(3)-A(".4")*u > A(".33329")
    assert 1/A(3)+A(".25")*u < A(".33336")
    a,b = A(".33329"),A(".417")
    assert 2*f < A(".79789") and 3*P/pi < A(".572")
    assert 2*phi(A(1)) < A(".484")
    assert a > A(".79789")*b and A(".79789")-A(".572") > A(".484")*b
    I = a*(b*b/2-b**4/4)-A(".572")*(b**3/3-b**5/5)-A(".484")*(b**4/4-b**6/6)
    H = 2*((A(".79789")-A(".572"))*(b**4/4-b**6/6)-A(".484")*(b**5/5-b**7/7))
    print("Charge coefficients", I,H)
    # Integrate half of a path. q is the scaled half-length.
    assert (-A("11.1")*u*b-u*u*b*b/2).exp() > A(".999")
    assert f/2 < A(".2")
    cap = A("48")
    K = A(0)
    for i in range(1,1001):
        q = A(i)/1000
        v = (A(".33336")+A(".2")*q).min(A(".5"))
        j = bc.quantile(v)
        term = (I-H*q)*(-q*q+j*j/2).exp()*A(".999")
        assert term > 0
        K += term/1000
        if i <= 700:
            # mean of the tail on [0,2q], decreasing
            x = 2*(q-A(".001"))
            m = A(".5") if i == 1 else (f-phi(x)+x*tail(x))/x
            assert A("1.012")*(m+c)*q < cap*K, i
        if i >= 700:
            assert cap*K > A("1.012")*(f-(A("1.35")*tail(A("1.35"))+f-phi(A("1.35")))/2+A("1.35")*c), i
    assert 3*(A("1.5")-(-z*z/(1+r)).exp())/(2*pi*r) < A(".30")
    assert (-3/(2*pi**2)+3/(2*pi*A(".75").sqrt())*
            (A(".25")-(r/2).asin()/(2*pi)))/(2*f) < -A(".075")
    loss = 1900*u+A("1e-20")/low
    debit = 2*f*A(".0601")*cap*(36*u*u).exp()/r**2
    print("Debits",debit,(P*loss-A(".075")+debit)/(1-u*loss))

    assert (P*loss-A(".075")+debit)/(1-u*loss) < A("2.5")
    assert A("2.5")*u+11*A(-60).exp() < delta
    beta = u*u/(2*(1+r)**2)
    assert 2*phi(A(1))*(144*beta+A("3.21")**2/16).exp() < 1
    assert (A("3.21")/(2*pi))**2 > A(".26")
    assert (10/pi)**2 < 11
    for x in [A(".26"), A(11)]:
        assert (2*pi*x).sqrt()*(-x).exp()*x.bessel_i(0) > (144*beta).exp()


def faces():
    a, tiny = A(".084"), A(".00017")
    m = 1/A(3)-A("1e-24")
    I = lambda x: phi(bc.quantile(x))
    assert I(a)+I(m-a)+2*I(m) > 2*(P+delta)
    q = A(2).sqrt()*(a+A("1e-24"))
    j = A("3.8")
    assert 3*j/(4*pi.sqrt())-A(".685")*j*j*q/2 > 1
    assert P*j*j < A("8.7")
    for x in [a,tiny]:
        assert I(x)/2 > delta+A("8.7")*(x+A("1e-24"))**2
    assert 2*(delta+A("8.7")*(tiny+A("1e-24"))**2) < A(".000523")
    assert 3*tiny+A("1e-24") < A(".00054")
    assert m-A(".00054") > A(".3327")
    assert (A(".1")-A("5.2")*u/r-A(".00002")) > A(".09")
    assert 2*I(A(".3327")) > P+delta
    assert delta+6*A(".00054")**2 < deleted
    assert A(".09")*rho(A(".1")) > A(".000523")


def radial():
    assert 1-(-A(".85")**2/2).exp() < A(".3327")
    assert (1-A(2).log())/pi < A(".098")
    assert 2/pi/4 < A(".21")
    for i in range(85,200):
        a,b = A(i)/100,A(i+1)/100
        assert 4*f*tail(a)*((b*b/2).exp()-1)/b < A(".21")
    assert delta+3*f*f*A(".00002") < E/4
    assert f*tail(A("3.18")) > E/4
    assert P+121*(E+deleted) < A(".77")


def pressure():
    U, t, k = A(".0001001"), A(".017"), 1/(2*f)
    assert u.asin() < U and low.asin() < A(".0000175")
    D = A(".00867")
    assert 100*delta/3+A("1e-20") < D
    x2 = 4*(1+A(2).sqrt())**2*(1-(1-D/P**2).sqrt())
    assert (P**2-D)*(1-x2.sqrt())/2 > A(".285")**2
    assert A(".77")+2*U**2+k*162*A(-60).exp()/low < A(".78")
    assert (301*U).exp()*196/A(".29")*3/(2*pi)+A(-60).exp()/low < 350
    assert 2*(-(A("6.5")-11*U)**2/2).exp() < A("1e-7")*f
    assert A(2).sqrt()*(350*U+A(".4")*t) < 1/A(12)
    assert (9*t).exp()/2 < A(".6")
    err = 6*((350*U+A(".8")*t)*A(".64")*U+A(".16")*t*t)+A("1e-7")
    tail9 = k/low*(145*(-(9-t)**2/2).exp()+t*(9+1/A(9))*A("-40.5").exp())
    slope = (err+tail9+A(".6")*A(".78")*t*t+(9*t).exp()*A("5.51")*U)/t
    price = A(2).sqrt()*slope/((1+r)*A(".285")*k*r)
    print("Price",price)
    assert price < A(".13")


def angles():
    assert A(".02")*rho(A("1.31")) > E/2
    mass = lambda a: (-a*a/2).exp()
    bad = 1-mass(A(".15"))+mass(A("2.7"))+pi*A("2.7")*E
    def weight(x):
        return 1/(x*x*rho(x))
    def sup(x):
        return weight(x)/rho(x)
    sums = [A(0)]
    for i in range(270):
        a, b = A(max(1,i))/100,A(i+1)/100
        sums.append(sums[-1]+weight(a).max(weight(b))/100)
    error = A(0)
    dev = {}
    for i in range(15,270):
        a,b = A(min(i,129))/100,A(max(i+1,131))/100
        left = a-A(".01")
        right = b+A(".21")
        assert (a-left)*rho(a) > E/2
        assert f*(tail(right)-tail(b)) < -E/2
        C = sums[max(i+1,131)]-sums[min(i,129)]+E*sup(left).max(sup(right))
        dev[i] = (2*E*C).sqrt()
        error += (mass(A(i)/100)-mass(A(i+1)/100))*(4*E*C).sqrt()
    gap = (2*pi*(A(".3327")-bad)-error)/(1-bad)
    print("Bad mass, gap, max deviation",bad,gap,max(dev.values()))
    assert gap > A("1.727") and bad < A(".0465")
    assert max(dev.values()) < pi/3
    assert (5+5*u)/(1-u*u) < A("5.01")
    for x,y,z,margin in [("1.04","1.7",".78",".03"),("1.7","2.21",".78",".09")]:
        x,y,z,m = map(A,[x,y,z,margin])
        x,y,z = x-m,y+m,z+m
        R = (y*y+z*z).sqrt()
        length = deleted/rho(R)
        print("Rectangle",x,y,z,R,length)
        assert R < A("2.5")
        assert y-x > A(".45")+14*u
        assert (y-x-2*m)*(2*z-2*m)*rho(R) > A(".00017")
        for i in range(15,270):
            b = A(i+1)/100
            if b < x or A(i)/100 > R:
                continue
            assert (z/x).atan()+dev[i] < gap/2, (i,dev[i],gap/2-(z/x).atan())
        assert (1+6/A("5.5"))*length+10*u < m
        assert (A(".45")-length)**2*rho(R) > A(".00054")


def front():
    x,y = A("1.05"),A(".78")
    for i in range(120):
        t,t2 = pi*i/240,pi*(i+1)/240
        k = x*t.sin()+y*t.cos()-A(".4")
        assert k > A(".37") and k < 2
        a = x+(t2.sin()-t.sin())/k
        b = y-(t.cos()-t2.cos())/k
        assert a*t2.sin()+b*t2.cos()-k > A(".399")
        assert x-t.sin()/k > 0
        x,y = a,b
    assert A("2.20") < x < A("2.21") and A(".046") < y < A(".047")
    assert A("2.21")**2+A(".78")**2 < A("2.4")**2
    assert A("2.4")*(A(".022")+1-A(".022").cos()**3) < A(".059")
    assert A(".011")*A(".022").cos() > A(".0025")
    assert 22*u+4*u*u < A(".0025")
    assert A(".337")*f-10000*u*u-2*A("-50").exp()/low > A(".13")
    print("Front tip",x,y)


if __name__ == "__main__":
    for test in (perimeter, faces, radial, pressure, angles, front):
        test()
