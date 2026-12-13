"""Directed bounds for slack packing, sector propagation and rigidity."""
from flint import arb as A, ctx
import check_three_cell_balanced_centers as bc
import check_three_cell_network_interactions as ni
import check_three_cell_sector_escape as se

ctx.prec = 176
pi, f, P = ni.pi, ni.f, ni.P
phi, tail, rho = ni.phi, ni.tail, ni.density
u, low = A("1.44e-5"), A("1.79e-6")
r = 1-u*u
eps = A(".00133")


def centers():
    C, R = A(".063465"), A(".33")
    assert A(".0601")*(R*R/(2-A("1.2")*(u/r)**2)).exp() < C
    M = A("1.33335")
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


def perimeter():
    z, c = A(".431"), A(".045")
    assert tail(z) < 1/A(3)-A(".20")*u-11*f*u/(1+r)
    assert A(".5")+A(".30")*u+11*f*u/(1+r) < 1-tail(z)
    assert (phi(z)-11*A(-50).exp())/(2*f) > A(".5")-c
    assert (111*u).exp() < A("1.002")
    assert 1/A(3)-A(".4")*u > A(".33332")
    assert 1/A(3)+A(".25")*u < A(".33334")
    a,b = A(".33332"),A(".417")
    assert 2*f < A(".79789") and 3*P/pi < A(".572")
    assert 2*phi(A(1)) < A(".484")
    assert a > A(".79789")*b and A(".79789")-A(".572") > A(".484")*b
    I = a*(b*b/2-b**4/4)-A(".572")*(b**3/3-b**5/5)-A(".484")*(b**4/4-b**6/6)
    H = 2*((A(".79789")-A(".572"))*(b**4/4-b**6/6)-A(".484")*(b**5/5-b**7/7))
    print("Charge coefficients", I,H)
    # Integrate half of a path. q is the scaled half-length.
    assert (-A("11.1")*u*b-u*u*b*b/2).exp() > A(".9999")
    assert f/2 < A(".2")
    cap = A("46.2")
    K = A(0)
    for i in range(1,1001):
        q = A(i)/1000
        v = (A(".33334")+A(".2")*q).min(A(".5"))
        j = bc.quantile(v)
        term = (I-H*q)*(-q*q+j*j/2).exp()*A(".9999")
        assert term > 0
        K += term/1000
        if i <= 700:
            # mean of the tail on [0,2q], decreasing
            x = 2*(q-A(".001"))
            m = A(".5") if i == 1 else (f-phi(x)+x*tail(x))/x
            assert A("1.002")*(m+c)*q < cap*K, i
        if i >= 700:
            assert cap*K > A("1.002")*(f-(A("1.35")*tail(A("1.35"))+f-phi(A("1.35")))/2+A("1.35")*c), i
    assert 3*(A("1.5")-(-z*z/(1+r)).exp())/(2*pi*r) < A(".30")
    assert (-3/(2*pi**2)+3/(2*pi*A(".75").sqrt())*
            (A(".25")-(r/2).asin()/(2*pi)))/(2*f) < -A(".075")
    loss = 1900*u+A("1e-20")/low
    debit = 2*f*A(".0601")*cap*(36*u*u).exp()/r**2
    print("Debits",debit,(P*loss-A(".075")+debit)/(1-u*loss))
    assert (P*loss-A(".075")+debit)/(1-u*loss) < A("2.16")
    assert (240*u).exp() < A("1.01") and f*(-(1+12*u)**2/2).exp() > A(".2")
    assert 11*A("-60.5").exp() < A(".001")*low**2
    assert A("2.161")+6*16*u < A("2.17")
    assert 5*A("2.17")+A(".001") < 11 and 60*A("2.17")+A(".01") < 131
    assert 100*A("2.161")/3+800*16*u+A("1.7")*131*u < A("72.3")
    D = A("72.3")*u
    x2 = 4*(1+A(2).sqrt())**2*(1-(1-D/P**2).sqrt())
    assert P*((1-(1-x2).sqrt())/2).sqrt() < A(".08")
    assert 2*P-14*D > A("1.18")
    for t, goal in [(".11",".195"),(".09",".172")]:
        t = A(t)
        k = 1-t
        v = 2*f*t/k
        assert A("1.5")*f/k*((1-2/pi)/(2*k*k)+
            (2*f*t/k+v)**2/2+v*f*(v/k+2*f+v)**2) < A(goal)
    for y in [A(".024"), A(".08")]:
        assert A("1.18")*(A(".11")*y-A(".0975")*A(".11")**2)-y*y > D
    for y in [A(".0225"), A(".024")]:
        assert A("1.18")*(A(".09")*y-A(".086")*A(".09")**2)-y*y > D
    assert 1/(2*P-14*D-1/A("2.624")) < A("1.27")
    assert 1/(2*P-A("1.27")*D-1/A("2.624")) < A("1.245")
    assert (P-14*D-A(".0225"))/A(2).sqrt() > A(".39")
    assert A("1.245")*A("72.3") < 91
    assert (A("1.245")*A("72.3")+131*u+A("2.161"))*u < eps


def seed(R,b):
    w = b*(R+b/2)
    assert b > 260*u and w < A(".68") and R < 3 and b <= A(".2")
    q = A("1.5")*w
    start = (A("1.36")*b*(1-(-q).exp())/q-A(".00516")-
             A(".3")*pi.sqrt()*b*b*(w/2).exp())/(6*A(".411"))
    assert start > 0
    area = (start**2-11*u*u/rho(R))*(-R*b).exp()
    assert area > 0
    return area


def strip(R,d,b,y,credit):
    D = d-b
    if credit > 0:
        assert seed(R,b)*rho(R+b) > 2*b*eps, (R,b)
    a = cost = B = A(0)
    for i in range(250,0,-1):
        q = rho(A(".502")*R+b+A(i)/100)*(-D*D/2).exp()
        slope = y*(-A(i)/75).exp()
        a += slope*q/100
        assert a < q*A(".4")
        cost += q*(1-(1-(a/q)**2).sqrt())/100
        B += slope**2*q/100
    lower = a*D-eps+credit-cost
    print("Strip cost",R,b,y,lower**2/(2*B))
    assert lower > 0 and lower**2/(2*B) > eps


def disk(R,d,b,one):
    v = seed(R,b).sqrt()
    stop = d.min(A("1.3"))
    assert b < stop
    cost = A(0)
    t = b
    denom = 1+A(3).sqrt() if one else A(2)
    factor = A(1) if one else A(".5")
    for i in range(1,201):
        z = b+i*(stop-b)/200
        cost += v*v*((d-t)*rho(R+t)-(d-z)*rho(R+z))
        v += ((pi.sqrt()-factor*eps/rho(R+z)/v)/denom).max(0)*(z-t)
        t = z
    return cost+(d-stop)*rho(R+stop)*v*v


def best(R,d,one):
    for j in [40,60,80,100,120,150,180,200,25]:
        b = A(j)/1000
        if disk(R,d,b,one) > eps:
            return j
    raise AssertionError((R,d,one))


def geometry():
    assert A(".33")*r-3*u > A(".329")
    assert (3*u/A(".329")).asin() < A(".001")
    assert A(3).sqrt()/2-A(".001") > A(".865")
    assert A(".5")+A(".001") < A(".502")
    assert A(1)-A(".4")**2 > A(".91")**2
    for R0, R1, b0, b1, y in [(329,335,48,80,31),(335,350,48,81,31),
                              (350,380,54,84,32),(380,430,65,90,35),
                              (430,500,78,100,40),(500,600,92,115,46)]:
        R, d = A(R1)/1000, A(".865")*R0/1000
        b, B, y = A(b0)/1000, A(b1)/1000, A(y)/100
        credit = seed(R,b)*rho(R+b)/(2*b)
        # If there is a good slice in the first ball, no credit is needed.
        for rad, debit in [(b,A(0)),(B,A(".90")*credit)]:
            strip(R,d,rad,y,debit)
    for j in range(600,1200,20):
        best(A(j+20)/1000,A(".865")*j/1000,True)
    assert eps/(A(".865")*A("1.1")) < 1/A(6)
    assert A("1.2")*r-A("1.1") > A(".09")
    assert 8*u*u/A(".09")**4 < 5/A(648)


def front():
    x,y = A("1.05"),A(".72")
    for i in range(60):
        t,t2 = pi*i/120,pi*(i+1)/120
        k = x*t.sin()+y*t.cos()-A(".132")
        assert k > A(".5") and k < 2
        a = x+(t2.sin()-t.sin())/k
        b = y-(t.cos()-t2.cos())/k
        assert a*t2.sin()+b*t2.cos()-k > A(".13")
        assert x-t.sin()/k > 0
        # Enclose the cap, including the vertical part below the arc.
        best((a*a+y*y).sqrt(),A(".866")*x-y/2,False)
        x,y = a,b
    assert abs(x-A("1.9875")) < A(".0001") and abs(y-A(".0498")) < A(".0001")
    assert (2**2+A(".72")**2).sqrt() < A("2.2")
    assert A(".0088")+A("2.2")*(1-A(".004").cos()**3) < A(".01")
    assert 22*u+4*u*u < A(".0005")
    assert A(".117")*f-10000*u*u-2*A("-50").exp()/low > A(".045")
    best((A("1.05")**2+A(".72")**2).sqrt(),A(".866")*A("1.04")-A(".36"),False)
    print("Front tip",x,y)


def pressure():
    t = A(".0065")
    k = 1/(2*f)
    assert (301*u).exp()*625/A(".29")*3/(2*pi) < 1100
    assert 2*(-(12-11*u)**2/2).exp() < A("1e-24")*f
    assert 1101*u+A(".4")*t < A(".02") and A(2).sqrt()*A(".02") < 1/A(12)
    assert (10/A(3)).sqrt()+121*eps < 2
    assert A(8).sqrt()+121*eps+121*(A("2.161")*u+6*(11*u*u)**2) < A("3.01")

    assert 2+2*u*u*A(".6")+k*162*11*u < A("2.04")
    assert (9*t).exp()/2 < A(".54")
    err = 6*((1101*u+A(".8")*t)*A(".64")*u+A(".16")*t*t)+A("1e-24")
    tail9 = k/low*(145*(-(9-t)**2/2).exp()+t*(9+1/A(9))*A("-40.5").exp())
    slope = (err+tail9+A(".54")*t*t*A("2.04")+(9*t).exp()*A("5.51")*u)/t
    print("Price slope",slope,A(2).sqrt()*slope/((1+r)*A(".39")*k*r))
    assert slope < A(".0266")
    assert A(2).sqrt()*slope/((1+r)*A(".39")*k*r) < A(".045")


def density():
    se.h, se.r = u,r
    se.density()
    se.entrance()
    se.arms()
    se.signed()
    for b,l,v,goal in [(".055",".81","1.23",".075"),(".01",".99","1.01",".10")]:
        b,l,v,goal = map(A,[b,l,v,goal])
        for c in [A(".84"),A("1.36")]:
            k=(l*c-A(".6")*v*b*pi.sqrt())/(3*v*A(".411"))
            if c < 1:
                assert 60*k > 20
            else:
                assert (k*(1-260*u/b)/2)**2 > goal
    assert (4*3*u+10*u*u)/r < A(".00018")
    assert A(".00018").exp()*(f+A(".011")) < A(".411")
    assert A("1.36")*(260*u+A(".00018")*A(".2")) < A(".00516")
    assert 4*3*u/(2*r) < A(".0001")
    for R, d in [('2', '.08'), ('3', '.39'), ('3.61', '1.44')]:
        R, d, b = A(R), A(d), A('.055')
        assert A(".075")*b*b*(d-b)*rho(R+b) > A("4.21e-8")


def signed():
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
    assert A(".10")*rho(A(".61"))*A(".014")*A(".01")**2 > 65*u*u
    assert 14*20*u < A(".2")
    assert 3*f/4*u*u*(-1/(8*u*u)).exp() < A("1e-10")*A("2e-13")
    for v, extra, cap in [("45",10,56), ("132",0,135), ("670",0,685)]:
        assert (1+u*u/4)*(A("1.004")*A(v)+extra) < cap
    assert (1+u*u/4)*A(".004")*A("5.3")+2*u*u.sqrt()+u*u < A(".085")
    assert (1+u*u/4)*A(".024")+u*u+A("1e-10") < A(".025")
    assert A(".32")*A(".025") < A(".009")
    print("Signed comparison through theta = 1.44e-5")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    centers()
    perimeter()
    pressure()
    density()
    geometry()
    front()
    signed()
