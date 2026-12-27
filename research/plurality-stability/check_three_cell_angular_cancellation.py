"""Directed scalar margins for ACA1–ACA4, with python-flint."""
from flint import arb as A, ctx

ctx.prec = 200
pi = A.pi()
f = 1/(2*pi).sqrt()
g, a, b = map(A, ("5e-9", 38000, 56000))
spacing = A(36000)
s = A(".45")


def phi(x):
    return f * (-A(x)**2/2).exp()


def density(x):
    return f*phi(x)


def lower_cut():
    # Outward displacement starting at radii 24 and 62.
    for t, M in [(24, ".50"), (62, ".434"), (200, ".411")]:
        assert f+2/A(t)+A(".0001")*A(24).sqrt() < A(M)
        assert 2*A(3).sqrt()*(-A(t)**2/16).exp() < A(".0001")
    def slope(D, l, u, t, M):
        return (A(D)*A(l)-A(".6")*A(t)*A(u)*pi.sqrt())/(6*A(u)*A(M))
    assert 38*slope(".84", ".993", "1.007", ".0004", ".5") > 10
    assert slope("1.36", ".993", "1.007", ".0004", ".434") > A(".51")
    assert slope("1.36", ".993", "1.007", ".0004", ".411") > A(".54")
    q = A(250)
    flux = (A("1.36")*A(".993")-A(".6")*A(".0004")*A("1.007")*pi.sqrt())/3
    assert flux*A(".51")*(1-62/q) > A(".17")
    assert (1+A(20)/q)*A("1.001")*(3*A("8.1")/q+2*pi*A(".009"))+A(".001") < A(".17")
    assert A(".92")*A("4.5") > 4
    assert A(".91")*A("3.6") > 8*f
    assert 6*phi(4)*250+6*f*270+A(".001") < 660

    assert slope("1.36", ".96", "1.041", ".0062", ".411")*(1-A(200)/3000) > A(".20").sqrt()
    assert (A(".96")*A("1.36")*A(".20").sqrt()-A(".6")*A(".0062")*A("1.041")*pi)/3 > A(".19")
    assert A(".001")+A("1.042")*(3*A(".04")+2*pi*(1+A(20)/3000)*A(".009")) < A(".19")
    assert A(".04")*(1-A(20)/b)/(1+A(20)/b)*(1-2*phi(8)/8) > A(".038")
    assert 2*A("1.2")*2*f*5/A(".038") < 300


def search():
    R = 22*b+1000
    assert g*(R+40) < A(".0062")
    x = A("6.4")*A(".0062")+A(".0001")
    assert (-x).exp() > A(".96") and x.exp() < A("1.041")
    d = A("6.6")*g*R
    assert (A("6.31")*g*R*(1+A(20)/2900)).exp()-1 < d < A(".041")
    assert (A("6.31")*g*R*(1+A(20)/2900)).exp() < A("1.042")
    assert A(".6")*A(".041").exp() < A(".63")
    assert A(".041").cosh() < A("1.001")
    c = A("6.4")
    den = 1-c*g*(R+16)
    assert (2*f*4*pi/3*A("1.001")+A(".63")*pi*g*R+A("1e-99")
            - c*g*(3*f*R-660))/den < A("3.45")
    # Four jumps and three jumps
    low = A("5.24")*b
    assert (2*f*(A("3.465")*low+80)+17001)/low < A("2.85")
    assert ((A("6.6")+c*(1+16/low))*A("2.85")+A(".63")*pi-c*(3*f-660/low))/den < 34
    assert 68*g/(2*f) > 300/low**2
    P = A("6.31")
    assert A("6.3")/(1-g*g/4) < P
    assert ((P*g/2)**2/2).exp()*(1+(P*g/2)**2/2) < 1+20*g*g
    assert 3*(A(".041").exp()/2+20*A("1.05")/(P*a)**2) < A("1.61")
    assert A("1.61")+A("3.375") < 5
    assert 2*(1+P*g*R) < 3
    ext = 4000+2*f*80
    cost = (c*(1+16/a)*(6*f+(ext+1)/a)-c*(3*f-660/a)
            +A(".63")*pi+A("6.6")*ext/a+2*f*5*P**2*g*R)/den
    print("Three-spoke cost", cost)
    assert cost < 13
    assert A("3.45")*A("2.4") < A("8.34")
    assert (A("3.45")*(b+40)+A("1e-40"))/(2*f*b) < A("4.34")
    assert 8*pi*R**2*A(130-512).exp() < A("1e-100")
    assert 8*pi*R**2*A(-200).exp() < A("1e-40")
    for gamma, C in [(".01", 365), (".05", 74), (".15", 29)]:
        assert A("1.001")*(f*(1+1/A(gamma))*A("8.34")+A("4.34")/4)*(1+100/b) < C

    def extra(q, T, loss=13):
        return 80+(2*T+1+loss*g*q*q)/(2*f)

    assert 2*A(3).sqrt() < A("3.465")
    assert 660/(2*f)+120+A(".01")+300*A(22).log() < 2000
    assert A("1.34")*22*b+2000 < A("1.89")*(22*b-low-365*22*b/8500)
    w = A("1.44")*b
    for q in [low, 22*b]:
        assert A(".465")*q+extra(q, 8500, 34)+1600+300*(q/w).log() < A(".9")*(q-w-200-74*q/2000)
    for Q, L in [(22*b, 8*b), (8*b+50, 3*b), (3*b+50, 2*b)]:
        assert extra(Q, 2000)+1600+300*(Q/w).log() < A(".9")*(L-w-200-74*L/2000)
    assert extra(2*b+50, 2000)+1600+300*((2*b+50)/b).log() < A(".7")*(w-b-200-29*w/210)
    assert g*(w+1000)*7 < A(".004")
    assert (1-187/(a-20))*A("1.006") > 1
    K = A("1.006")*(2*f*extra(w, 210)+661+450*((b+20)/(a-20)).log())
    assert A(".999")*(A(".04")*(a-20)-9)-8*f > 1500
    assert 4*f/1500 < A(".002")
    assert A("2.53")*(a-20)/(A(".04")*(a-20)-48) < 106
    J = (1+40/a)**2*(6*f+K/(b-a))
    D = (1+106/(a-20))*(A("2.002")*J-A("1.002")*(6*f-A("2e-12")))+A("1e-27")-6*f
    print("Sorting excess", D)
    assert D < A(".218") and 3*D.sqrt()+4*pi*b*A(-400).exp() < A("1.41")
    assert 2*A("1.26")*A("1.41")+1 < 8

    D0 = ((660+2*f*60+8)/(2*f*a)
          +(c*(1+16/a)*6*f-c*(3*f-660/a)+A(".63")*pi
            +A("6.6")*(2*f*60+7)/a)*g*b/(2*f)+A("1.61")*(P*g*b)**2)
    w0 = A(".45")
    assert D0+A("1.5")*P*g*b*w0 < w0*w0/6
    assert 1+w0 < 2*A(".75").cos()
    # Interior marks, charging the local mismatch
    assert A("1.5")*a-240 > 56000
    assert 48*A("1.41")/56000 < A(".0013")
    assert 2*(A(".0013") + 6*pi*(b+40)*phi(24)/24) < 106*A("2.3")/(a-20)
    assert (1+106/(a-20))*A("2.3")+A("1e-27") < 6*f
    assert 2*(a-20)*(A(21)/(2*(a+40))).sin() > 20
    z = A(".205")
    assert D0+6*P*g*b*z < A(".75")*z*z
    assert (1+20/a)/(1-20/a)/((1-20/a)**2-z*z).sqrt() < A("1.003")/(1-z*z).sqrt()
    assert (1+40/a)/(1-20/a)/((1-20/a)**2-z*z).sqrt() < A("1.004")/(1-z*z).sqrt()
    assert A("1.004")*20*z/(1-z*z).sqrt() < 5
    delta = A("1.003")*f*(A(3)/2).sqrt()*z/(1-z*z).sqrt()
    u = (A(".218")/A("1.4")).sqrt()
    assert (u+delta)*A(".5")+A(".218")/(4*A(".87")) < A(".87")/A("2.8")+A(".87")*delta/(A("1.4")*u)
    I = u*u/2+2*u*delta+A(".0013")**2+A("1e-27")
    print("Signed mixed integral below", I)
    assert I < A(".163")


def mills(l):
    x = A(3).sqrt()*l
    return (x/A(2).sqrt()).erfc()/(2*phi(x))


def anchors():
    # Rectangles for the capped lag moment, both tails included.
    L = A("1.6")
    M, N = A(0), A(0)
    n = 16000
    dx = L/n
    x, k, v = A(0), 1/pi, A("1.4")*mills(0)
    for i in range(1, n+1):
        y = i*dx
        h = (-2*y*y).exp()/pi
        w = A("1.4")*mills(y)
        assert (x < w or x > w) and (y < v or y > v)
        M += x*h*min(x, w)*dx
        N += k*min(y, v)**2*dx
        x, k, v = y, h, w
    print("Capped lag constants", N.sqrt()/M, A(".7")/M)
    assert M > A(".04") and N.sqrt()/M < A("4.68") and A(".7")/M < A("17.3")
    assert 1/(8*M*mills(L)) < 10
    Q = A(3000)
    assert (3*A(".501")**2).sqrt()-(1-A(".501")**2).sqrt() > 6/Q
    assert 4*(1-A(-9).exp())/(2*pi.sqrt())*7 > 2*A(14).sqrt()
    assert 4*(1-A(-4).exp())/(2*pi.sqrt())*7 > 2*A(14).sqrt()
    assert 4*(1-A(-1).exp())/(2*pi.sqrt())*11 > 2*A(14).sqrt()
    assert (A(90).sqrt()+A("1.01")*A("2.5"))/A(".007").sqrt() < 145
    assert A("1.01")*10/A(".007") < 1500
    assert A(".508")+7*A(".0004") < A(".511")
    assert A(".02")*160 > pi
    assert (A(1415)/10000)**2 > A(".02")
    for i in range(1, 1416):
        x, y = A(i-1)/10000, A(i)/10000
        ell = A(".508")+7*y*y
        d = ell+L/Q
        anchor = (145+1500*y)/Q
        h = anchor+ell.sqrt()*A("4.68")+A("17.3")*y
        m = d*anchor+(d**3/3).sqrt()*A("4.68")+A("17.3")*d*y
        p = A(3).sqrt()/2*h**2*y+A("2.5")*ell.sqrt()/Q+10*y/Q
        assert m < p or p < m
        cost = 3*(m+min(m, p)+14*y+(150*y+A(".75")*A(40).sqrt())/Q)
        assert cost < A("3.1")+(115 if i <= 200 else 160)*x, (i,cost)

    k = (-A(".5")).exp()/pi
    assert 1/(4*k)+1/(2*mills(A(".5"))*k) < A("5.25")
    assert A("7.5")*pi/(2*mills(A(1))) < 27
    assert 20+2*11+8*7+4*42+27 < 294
    r = 1-2*phi(3)/3
    assert r*f*(1-A(7)/48) > A(1)/3
    assert r*4*(f-phi(2))*A(".74") > 1
    assert 90*A(".74") < 70
    assert 1/f < A("2.51")
    assert 7*3+48+1 <= 70


def refits():
    assert (A("6.31")*g*4*b).exp() < A("1.008")
    assert A("6.31")*4*g*b < A(".008")
    assert 4*g*b*A("1.008") < A(".0013")
    assert A("6.31")*A("1.008") < A("6.4")
    assert 8*pi*(2*b)**2*A("-60.5").exp() < A("1e-14")
    assert A("6.4")*2*f+A(".006")*(pi/2).sqrt()+A(".61") < A("5.75")
    assert A(".96")*a > spacing
    assert 2*A(".096")/A(3).sqrt() < A(".111")
    assert A(".57")-A(".111") > s and A(".81")+A(".111")+A(".004") < A(".96")
    assert A(".806")**2-A(".78")**2 > A(".20")**2
    assert A(".222") < A(".96")*s
    assert A(".56")*s-A(".06")-8*A(".011") > A(".096")
    assert A(".06")+8*A(".011") < A(".20")
    assert (A(2)*(1+A(".21")**2/(4*A(".57")**2))).sqrt() < A("1.45")
    assert A(".57")*8 > A("4.3") and A(".57")*6 > A("3.3")
    assert 12*f < A("4.8") and 16*f < A("6.4")

    # Stage -1 bounds the offset before shrinking the initial support.
    for base in range(38000, 56000, 100):
        lo, hi = A(base), A(base+100)
        force = A("4.04")*A(".163")
        for j in range(-1, 5):
            q = A("1.21" if j < 0 else "1.111") if j <= 0 else A(".87")/s
            assert lo*q > 3000
            x = (A(".0004")*q).sqrt()
            t = A("5.75")*g*hi*q
            p = t*A("3.1")*q.sqrt()
            C = (force+A("1e-14"))/lo
            assert (A(".99")-160*t)*x*x-p*x > C
            R = A(".99")-115*t
            E = (p/2+(p*p/4+R*C).sqrt())/R
            assert E < A(".011"), (base,j,E)
            ell = A(".511")
            height = (145*E/(q.sqrt()*lo)+1500*E**2/(q*lo)
                      +(ell*q).sqrt()*A("4.68")*E+A("17.3")*E**2
                      +A("2.5")*(A(".00008")/lo).sqrt()+A(".00080"))
            t0 = A(".0294" if j < 2 else ".04")
            assert height+t0 < A(".096")*A(3).sqrt()/2, (base,j,E,height)
            t = t0*lo
            assert t > 55
            alpha = A(".008") if t < 130 else A(".06")
            if t >= 300:
                alpha = A(".15")
            assert 2*t0*(12500/lo+20)*E**2+(40*t0).sqrt()*E/lo < alpha*t0**2, (base,j,t,E,alpha)
            if j < 0:
                continue
            if j == 4:
                assert E*hi.sqrt() < A(".070"), (base,E*hi.sqrt())
                break
            assert lo > 3400 and 11/lo < A(".004") and A(".01")*lo > 23
            if j == 0:
                assert (A("4.68")*(q-A(".57")).sqrt()+A("17.3")*E
                        +A(6250).sqrt()/lo+10000*E/lo) < A("4.3")
            else:
                assert ((q-A(".57"))/A(".178")).sqrt()+27*E+A(44000).sqrt()/lo+44000*E/lo < A("3.3")
            assert A("1.45")*A("4.3" if j == 0 else "3.3")*E < A(".06")
            D = A(".209")-(630 if j == 0 else 70)*E**2
            assert D > 0
            if j == 0:
                c = (40/D).sqrt()+(21/D).sqrt()+A("6.4")+294*E/D
            else:
                c = (3/D).sqrt()+(A("2.51")/D).sqrt()+A("4.8")+70*E/D
            force = A("3.03")*c*c*E*E
            lo, hi = lo*s, hi*s
    assert (A(".51")*(1-A(62)/300))**2 > A(".15")
    assert (A(".51")*(1-A(62)/130))**2 > A(".06")
    assert 2*f*A(14).sqrt()*A(".070")**2/(1-g*g/4)**A("1.5") < A(".015")
    print("Four refits give terminal root below .070")


def nearest():
    tau = A(".00605")
    assert A(".2025")*spacing*g < tau**2
    assert A(".12")*spacing > 4300 and A(".24")*tau < A(".00146")
    assert A("6.15")+A("1.18")*2*tau < A("6.20")
    assert A(".1")+A("1.18")*A(".2") < A(".34")
    assert (-A("6.4")*A("1.18")*2*tau).exp() > A(".89")
    assert (-A(".34")*A("1.18")*A(".2")).exp() > A(".89")
    assert 12*A("1.68")**2/(A(".89")*A(".021")) < 1820
    for radius, l, u, alpha, k, units in [
            (".00146", ".99", "1.01", ".25", "6.4", 4300),
            (".024", ".99", "1.01", ".25", ".4", 4300),
            (".00605", ".96", "1.041", ".2", "6.4", 38000),
            (".04", ".78", "1.28", ".10", 6, 100000)]:
        t, l, u, k = map(A, (radius, l, u, k))
        assert (-k*t-A(".000001")).exp() > l and (k*t+A(".00001")).exp() < u
        slope = (l*A("1.36")-A(".6")*t*u*pi.sqrt())/(6*u*A(".411"))
        assert (slope*(1-A(200)/units))**2 > A(alpha)
    assert (A(".51")*(1-A(62)/200))**2 > A(".10")
    assert A(".45")*(spacing/g).sqrt() > 38000
    assert (-tau*A("6.4")).exp() > A(".95")
    assert (A(3).sqrt()/20-tau)*A(".2")*A(".95")*330*A(".2025") > 1
    assert (A("6.4")*spacing*g/2).exp() < A("1.001")
    assert 4*A("1.001")*(-A("6.14")**2/2).exp()/(pi*spacing**2*A("2.5e-9")) < A("3e-9")
    print("Nearest-neighbor charge below 2150/d0")


def contact():
    P = 3*f/2
    assert 2*(17900+32) < spacing
    assert A(".99")*(6*f*17900-661) > 41500
    r = A(1, g*g)
    cross = 3/(4*pi*(1-r*r/4).sqrt()*f)*(A(1)/4-(r/2).asin()/(2*pi))
    k = (3*f**3-cross)/f**2
    assert 0 < k < A(".49") and 0 < cross < A(".116")
    assert 81*g+9*32 < 300
    assert 3*f*256*(256*g).exp()+300*cross/f**2 < 999
    t = A(".08")
    v = t*2*f/(1-t)
    assert A("1.5")*f/(1-t)*((1-2/pi)/2/(1-t)**2+2*v**2+v*f*(v/(1-t)+2*f+v)**2) < A(".18")
    feedback = 24*(A(".49")+1000*g)*2150/spacing
    print("Feedback below", feedback)
    assert feedback < A(".71")
    for start, base, slack, rim, Y in [
            ("6.2", "3e-8", "1e-9", "3e-9", "3e-6"),
            ("8.9", "1.6e-13", "5e-15", "0", "1.4e-11")]:
        start, base, slack, rim, Y = map(A, (start, base, slack, rim, Y))
        seam = (-start**2/2).exp()
        assert (start+A(".01"))*seam+24*seam**2+A(".61")*(10000*g*g+A("1e-55")) < base-slack
        lower = base-A(".49")*g*f**2 if start < 7 else slack
        eps = base+(A(".49")+1000*g)*A(".48")/41500
        D = 200*eps/11
        for prev, t, coeff, bound in [(14*D, "1.8", ".52", 36), (36*eps, "4.5", ".82", 24)]:
            t = A(t)
            den = t-A(".09")*t*t
            assert A(".08")*2*f*seam < A(".01")*lower*den
            assert t*(2*P*prev).sqrt() < A(".08")
            assert 2*P-14*D-1/den > A(coeff)
            assert 1+(200/A(11)+A(".01"))/A(coeff) < bound
        assert 24*(base+1000*g*g*f*f+(A(".49")+1000*g)*rim) < Y*(1-feedback)
    assert (A("6.2")+1/A("6.2"))*(-A("6.2")**2/2).exp() < A("3e-8")
    assert Y*2150/spacing/A("2.49e-9") < density(".1")
    assert A(".096")*A(".10")*A(".04")**2*density("4.55") > Y
    assert A(".05")*A(".10")*A(".03")**2*density("1.03") > Y
    assert A("2.5")*(A(3).sqrt()/2-A(".01"))-2 > A(".136")
    assert A("2.5")/(1-g*g/2)+2 < A("4.51")
    assert 2*Y/A(".14") < A(".035e-6") and density(".101") > A(".14")
    length = A(".000059")
    a1, a2 = A(0), A(0)
    for i in range(100):
        r = density(A(".101")+A(i+1)/100)
        a1 += 1/(100*r)
        a2 += (1-A(i)/100)**2/(100*r)
    assert a1 < A("8.01") and a2 < A("2.32")
    assert a2+(length+Y/density("1.101"))/density(".101") < A("2.33")
    assert (2*Y).sqrt()*(A("8.01").sqrt()+A("2.33").sqrt()) < A(".000059")
    assert 2*A(".0000605")/A(3).sqrt() < A(".00007")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    lower_cut()
    search()
    anchors()
    refits()
    nearest()
    contact()
    print("ACA1–ACA4 margins passed")
