"""Directed scalar margins for DPC1–DPC4, with python-flint."""
from fractions import Fraction

from flint import arb as A, ctx

ctx.prec = 200
pi = A.pi()
f = 1/(2*pi).sqrt()
g, a, b = map(A, ("1e-8", 21800, 35000))
spacing = A(20900)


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
    R = 15*b+1000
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

    assert 8*pi*R**2*A(130-512).exp() < A("1e-100")
    assert 8*pi*R**2*A(-200).exp() < A("1e-40")
    assert A("3.45")*A("2.4") < A("8.34")
    assert (A("3.45")*(b+40)+A("1e-40"))/(2*f*b) < A("4.34")
    # Trace term only on circles of energy below five.
    assert A("1.001")**2*(f*A("8.34")+A("4.34")/4) < 5
    for gamma, C in [(".01", 200), (".025", 80), (".15", 14)]:
        assert A("1.001")*f*A("1.2")*2*f*5/A(gamma) < C
    low = 4*b
    w = A("1.30")*b
    assert 660/(2*f)+120+A(".01")+300*A(15).log() < 2000
    assert A("1.34")*15*b+2000 < A("1.89")*(15*b-low-5*15*b/1200)
    assert (2*f*(A("3.465")*low+80)+2801)/low < A("2.85")
    assert ((A("6.6")+c*(1+16/low))*A("2.85")+A(".63")*pi-c*(3*f-660/low))/den < 34
    assert 68*g/(2*f) > 300/low**2
    for q in [low, 15*b]:
        B = 80+(2801+34*g*q*q)/(2*f)
        assert A(".465")*q+B+1600+300*(q/w).log() < A(".95")*(q-w-200-5*q/570)
    assert 2*A(3).sqrt() < A("3.465")

    # SCM2 (8) throughout the remaining searches.
    def extra(q, T):
        x = g*q
        H = 894+(4200+31*(250+300*(q/4000).log()))*x+31*g*4000**2
        y = x*q.sqrt()
        z = A("20.2")*y+(12*(H+194)+1850*y*y).sqrt()
        return (H+A("2.62")*T+A("6.72")*y*z+480*y*y)/(1-31*x)-830

    assert 127/A(4000) < A(".05")
    assert (1-A(20)/4000)/(1+A(20)/4000)*A(".04")*(1-phi(8)/4) > A(".038")
    assert A("1.005")**2*(f*21*A("8.34")+A("4.4")/4) < 74
    assert (A("6.3")+2*b*g)/(1-g*g/4) < A("6.31")
    P = A("6.31")
    assert ((P*g/2)**2/2).exp()*(1+(P*g/2)**2/2) < 1+20*g*g
    assert 3*(A(".041").exp()/2+20*A("1.05")/(P*4000)**2) < A("1.61")
    assert (1+A(16)/4000)**2/(2*(1-g*g/4)) < A(".51")
    assert extra(15*b, 650)+1600+300*(15*b/w).log() < A(".95")*(2*b-w-200-5*2*b/570)
    assert extra(2*b+50, 650)+1600+300*((2*b+50)/b).log() < A(".70")*(w-b-200-5*w/101)
    assert extra(w, 115) < 486
    assert (1-187/(a-20))*A("1.009") > 1
    K = A("1.009")*(2*f*486+661+450*((b+20)/(a-20)).log())
    assert A(".999")*(A(".04")*(a-20)-9)-8*f > 830
    assert 4*f/830 < A(".002")
    assert A("2.53")*(a-20)/(A(".04")*(a-20)-48) < 106
    J = (1+40/a)**2*(6*f+K/(b-a))
    D = (1+106/(a-20))*(A("2.002")*J-A("1.002")*(6*f-A("2e-12")))+A("1e-27")-6*f
    print("Sorting excess", D)
    assert D < A(".23") and 3*D.sqrt()+4*pi*b*A(-400).exp() < A("1.45")
    assert 2*A("1.26")*A("1.45")+1 < 8
    D0 = ((660+2*f*60+8)/(2*f*a)
          +(c*(1+16/a)*6*f-c*(3*f-660/a)+A(".63")*pi
            +A("6.6")*(2*f*60+7)/a)*g*b/(2*f)+A("1.61")*(P*g*b)**2)
    w0 = A(".56")
    assert D0+A("1.5")*P*g*b*w0 < w0*w0/6
    assert 1+w0 < 2*A(".66").cos()
    # Interior marks, charging the local mismatch
    assert A("1.32")*a-240 > 28500
    assert 48*A("1.45")/28500 < A(".0025")
    assert 2*(A(".0025") + 6*pi*(b+40)*phi(24)/24) < 106*A("2.3")/(a-20)
    assert (1+106/(a-20))*A("2.3")+A("1e-27") < 6*f
    assert 2*(a-20)*(A(21)/(2*(a+40))).sin() > 20
    z = A(".26")
    assert D0+6*P*g*b*z < A(".75")*z*z
    assert (1+20/a)/(1-20/a)/((1-20/a)**2-z*z).sqrt() < A("1.003")/(1-z*z).sqrt()
    assert (1+40/a)/(1-20/a)/((1-20/a)**2-z*z).sqrt() < A("1.004")/(1-z*z).sqrt()
    assert A("1.004")*20*z/(1-z*z).sqrt() < 6
    delta = A("1.003")*f*(A(3)/2).sqrt()*z/(1-z*z).sqrt()
    u = (A(".23")/A("1.4")).sqrt()
    assert (u+delta)*A(".5")+A(".23")/(4*A(".87")) < A(".87")/A("2.8")+A(".87")*delta/(A("1.4")*u)
    I = u*u/2+2*u*delta+A(".0025")**2+A("1e-27")
    print("Signed mixed integral below", I)
    assert I < A(".20")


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
    Q = A(1300)
    assert (3*A(".501")**2).sqrt()-(1-A(".501")**2).sqrt() > 2/Q
    assert 4*(1-A(-4).exp())/(2*pi.sqrt())*7 > 2*A(14).sqrt()
    assert 4*(1-A(-1).exp())/(2*pi.sqrt())*11 > 2*A(14).sqrt()
    assert (A(90).sqrt()+A("1.01")*A("2.5"))/A(".007").sqrt() < 145
    assert A("1.01")*10/A(".007") < 1500
    assert A(".508")+7*A(".0004") < A(".511")
    assert A(".02")*165 > pi
    assert A(3).sqrt()*A("1.6") < A(".01")*(A(3).sqrt()*A(".501")*Q-4)
    assert (A(1415)/10000)**2 > A(".02")
    for lower, C, B in [(1300, "3.2", 118), (20000, "2.98", 110)]:
        Q = A(lower)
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
            assert cost < A(C)+(B if i <= 200 else 165)*x, (i,cost)

    k = (-A(".5")).exp()/pi
    assert 1/(4*k)+1/(2*mills(A(".5"))*k) < A("5.25")
    assert A("7.5")*pi/(2*mills(A(1))) < 27
    assert 20+2*11+8*7+4*42+27 < 294
    r = 1-2*phi(3)/3
    assert r*f*(1-A(7)/48) > A(1)/3


def binary():
    assert 2*f*A(".15")/2 < 2*A(".08")*phi(".08")
    assert f/phi(".08")*6 < A("6.1")
    assert phi(".58")-A(".15")*phi(1) > A(".29")
    assert phi(".7") > A(".15")*phi(1)
    assert A(".7")*phi(".7")-A(".075")*f > A(".145")
    assert 2/A(".29") < 7
    assert 3/A(12)**2 < A(".021") and 3/A(".15")**2 < 134
    M = 2*f*(A(".5")-phi(3)/3-3*phi(3))
    assert M > A(".38")
    assert 3*f/M < A("3.2") and 1/M < A("2.7") and f/M < A("1.1")
    assert (1+4*5)*14 == 294
    assert 2*phi(5)/5*7*4*A("1.111")*b < 1


def refits():
    assert (A("6.31")*g*4*b).exp() < A("1.01")
    assert 4*g*b*A("1.01") < A(".0015")
    assert A("6.31")*A("1.01") < A("6.4")
    assert 8*pi*(2*b)**2*A("-60.5").exp() < A("1e-14")
    assert A("6.4")*2*f+A(".006")*(pi/2).sqrt()+A(".61") < A("5.75")
    assert A(".96")*a > spacing
    # q, sector error, offset, observation radius, left, right, cap, next fraction,
    # motion, forward cutoff for the next binary strip
    rows = [
        ("1.26", ".096", ".111", ".023"),
        ("1.111", ".086", ".10", ".022", ".55",".798",".826",".445",".067",".56"),
        (".893", ".117",".136",".023", ".58",".78",".814",".44",".05",".53"),
        (".864", ".10",".116",".032", ".55",".79",".826",".42",".03",".53"),
        (".856", ".10",".116",".04", ".55",".79",".826",".42",".02",".53"),
        (".846", ".18",".208",".085")]
    terminal = []
    for base in range(21800, 35000, 100):
        lo, hi = A(base), A(base+100)
        force = A("4.04")*A(".20")
        scale = A(1)
        for j, row in enumerate(rows):
            q, width, off, rad, *rest = map(A, row)
            q /= scale
            assert lo*q > 1300
            x = (A(".0004")*q).sqrt()
            t = A("5.75")*g*hi*q
            coeff, B = (A("2.98"), 110) if lo*q >= 20000 else (A("3.2"),118)
            p = t*coeff*q.sqrt()
            C = (force+A("1e-14"))/lo
            assert (A(".99")-165*t)*x*x-p*x > C
            R = A(".99")-B*t
            E = (p/2+(p*p/4+R*C).sqrt())/R
            height = (145*E/(q.sqrt()*lo)+1500*E**2/(q*lo)
                      +(A(".511")*q).sqrt()*A("4.68")*E+A("17.3")*E**2
                      +A("2.5")*(A(".00008")/lo).sqrt()+A(".00080"))
            assert (width*A(3).sqrt()/2-rad)*lo > 1
            assert height+rad < width*A(3).sqrt()/2
            assert 2*rad < width and 2*width/A(3).sqrt() < off
            t = rad*lo
            assert t > 55
            alpha = A(".008") if t < 80 else (A(".51")*(1-62/t))**2
            assert 2*rad*(12500/lo+7)*E**2+4*(40*rad).sqrt()*E/lo < alpha*rad**2
            if j == 0:
                assert 1+Fraction(row[2]) == Fraction(rows[1][0])
                continue
            if j == 5:
                terminal.append(E*hi.sqrt())
                assert off*2+A(6)/lo < A(".91")
                assert E*hi.sqrt() < A(".058")
                assert (A(".91")-off)*A(3).sqrt()/2 > width
                break
            L, U, cap, scale, motion, forward = rest
            assert Fraction(row[6])+Fraction(row[8]) == Fraction(rows[j+1][0])
            assert cap+off+11/lo < A(".96") and L-off > scale and 2*off < A(".91")*scale
            if j == 1:
                c0 = A("4.68")*(q-L).sqrt()+A("17.3")*E+A(6250).sqrt()/lo+10000*E/lo
                D = U-L-A(".001")-294*E**2
                c = (40/D).sqrt()+(21/D).sqrt()+A("5.6")+295*E/D
                assert c0/L < 7
            else:
                assert (L-A(rows[j-1][-1]))*lo > 14
                c0 = ((q-L)/A(".38")).sqrt()+A("3.2")*E+A(2700).sqrt()/lo+1100*E/lo+A("6.1")/lo
                D = U-L-A(".022")-134*E**2
                c = (7/D).sqrt()+A("3.2")+7*E/D
                assert c0/L < 4
            assert D > 0
            assert (A(2)*(1+(U-L)**2/(4*L*L))).sqrt() < A("1.46")
            assert A("1.46")*c0*E < motion
            turn = (7 if j == 1 else 4)*E
            assert forward*scale-motion-turn > width
            assert L-11/lo > motion+turn and L-11/lo > width
            assert ((cap-11/lo)**2-U**2).sqrt() > motion+turn
            assert ((cap-11/lo)**2-U**2).sqrt() > width
            force = A("3.03")*c*c*E*E
            lo, hi = lo*scale, hi*scale
    print("Maximum terminal root bound", max(terminal, key=float))
    assert 2*f*A(14).sqrt()*A(".070")**2/(1-g*g/4)**A("1.5") < A(".015")


def projection():
    def sin(d):
        return (d*pi/180).sin()

    def cos(d):
        return (d*pi/180).cos()

    tau = A(".0076")
    assert A(".52")**2*spacing*g < tau**2
    r = A(".18")
    assert r*spacing > 3700 and 2*r*tau < A(".00274")
    assert sin(22) > 2*r
    assert 2*cos(66)*(A(".23")*sin(14)).sqrt()*r > A(".034")
    h = (sin(68)+r+r*cos(74))/sin(74)
    assert h*h+r*r < A("1.22")**2
    assert A("6.15")+A("1.22")*2*tau < A("6.20")
    assert A(".1")+A("1.22")*A(".2") < A(".35")
    assert (-A("6.4")*A("1.22")*2*tau).exp() > A(".88")
    assert (-A(".35")*A("1.22")*A(".2")).exp() > A(".88")
    pair = 15*(A("1.22")**2+A(".125"))/(A(".88")*A(".034"))
    print("Paired charge", pair)
    assert pair < 810
    for radius, l, u, alpha, k, units in [
            (".00274", ".982", "1.018", ".23", "6.4", 3700),
            (".036", ".985", "1.015", ".23", ".4", 3700),
            (".0076", ".952", "1.051", ".20", "6.4", 23000),
            (".04", ".78", "1.28", ".10", 6, 100000)]:
        t, l, u, k = map(A, (radius, l, u, k))
        assert (-k*t-A(".000001")).exp() > l and (k*t+A(".00001")).exp() < u
        slope = (l*A("1.36")-A(".6")*t*u*pi.sqrt())/(6*u*A(".411"))
        assert (slope*(1-A(200)/units))**2 > A(alpha)
    assert (A(".51")*(1-A(62)/100))**2 > A(".036")
    assert A(".52")*(spacing/g).sqrt() > 23000
    assert (-tau*A("6.4")).exp() > A(".95")
    assert (A(3).sqrt()/20-tau)*A(".2")*A(".95")*260*A(".52")**2 > 1
    assert (A("6.4")*spacing*g/2).exp() < A("1.001")
    assert 4*A("1.001")*(-A("6.14")**2/2).exp()/(pi*spacing**2*A("5e-9")) < A("4e-9")
    print("Total charge below 1070/d0")


def contact():
    P = 3*f/2
    assert 2*(10400+32) < spacing
    assert A(".99")*(6*f*10400-661) > 23900
    r = A(1, g*g)
    cross = 3/(4*pi*(1-r*r/4).sqrt()*f)*(A(1)/4-(r/2).asin()/(2*pi))
    k = (3*f**3-cross)/f**2
    assert 0 < k < A(".49") and 0 < cross < A(".116")
    assert 81*g+9*32 < 300
    assert 3*f*256*(256*g).exp()+300*cross/f**2 < 999
    t = A(".08")
    v = t*2*f/(1-t)
    assert A("1.5")*f/(1-t)*((1-2/pi)/2/(1-t)**2+2*v**2+v*f*(v/(1-t)+2*f+v)**2) < A(".18")
    feedback = 24*(A(".49")+1000*g)*1070/spacing
    print("Feedback below", feedback)
    assert feedback < A(".61")
    for start, base, slack, rim, Y in [
            ("6.2", "3e-8", "1e-9", "4e-9", "2.2e-6"),
            ("8.9", "6.3e-13", "5e-15", "0", "4.2e-11")]:
        start, base, slack, rim, Y = map(A, (start, base, slack, rim, Y))
        seam = (-start**2/2).exp()
        assert (start+A(".01"))*seam+24*seam**2+A(".61")*(10000*g*g+A("1e-55")) < base-slack
        lower = base-A(".49")*g*f**2 if start < 7 else slack
        eps = base+(A(".49")+1000*g)*A(".48")/23900
        D = 200*eps/11
        for prev, t, coeff, bound in [(14*D, "1.4", ".37", 51), (51*eps, "3.1", ".74", 26), (26*eps, "4.45", ".81", 24)]:
            t = A(t)
            den = t-A(".09")*t*t
            assert A(".08")*2*f*seam < A(".01")*lower*den
            assert t*(2*P*prev).sqrt() < A(".08")
            assert 2*P-14*D-1/den > A(coeff)
            assert 1+(200/A(11)+A(".01"))/A(coeff) < bound
        assert 24*(base+1000*g*g*f*f+(A(".49")+1000*g)*rim) < Y*(1-feedback)
    assert (A("6.2")+1/A("6.2"))*(-A("6.2")**2/2).exp() < A("3e-8")
    assert Y*1070/spacing/A("4.99e-9") < density(".1")
    assert A(".096")*A(".10")*A(".04")**2*density("4.55") > Y
    assert A(".05")*A(".10")*A(".03")**2*density("1.03") > Y
    assert 2*Y/A(".14") < A(".018e-6") and density(".101") > A(".14")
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
    binary()
    refits()
    projection()
    contact()
    print("DPC1–DPC4 margins passed")
