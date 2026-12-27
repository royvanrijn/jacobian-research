"""Directed estimates for paired orientation and the nested search, POI1–POI4."""
from fractions import Fraction

from flint import arb as A, ctx

ctx.prec = 200
pi = A.pi()
f = 1/(2*pi).sqrt()
g, a, b = map(A, ("2.7e-8", 18100, 32800))
spacing = A(17300)


def phi(x):
    return f * (-A(x)**2/2).exp()


def density(x):
    return f*phi(x)


def orientation():
    c = A("1.59")
    assert 4*f > c
    # Maximal fall and oscillation of (a-x) phi(x), -c <= a <= c.
    def value(x):
        return (c-x)*phi(x)
    left, right = (c-(c*c+4).sqrt())/2, (c+(c*c+4).sqrt())/2
    assert value(left)-value(right) < A(".76")
    for j in range(3000):
        a,b = A(j)/1000,A(j+1)/1000
        assert (1+c*b-a*a)*phi(a) < A(".55")
    assert 1+c*3-9 < 0
    def I(x):
        return ((1-2*(-x*x).exp()+(-4*x*x).exp())/(2*pi.sqrt())
                +x*((2*x).erf()-x.erf()))
    B = A("3.28")
    assert f+c/4 < B*I(A("1.08"))
    # On [0,.1] the second branch is always dominated by the first.
    H = A(".76")/A(".55")
    assert 2*A(".708")**2 > 1
    assert B*(A(".608")*(-A(".808")**2).exp()/pi.sqrt()+(H.erf()-A(".808").erf())/2) > A(".55")*H
    assert B*phi(0)*A(2).sqrt()*(-A(".16")).exp() > A(".55")
    # Integrate the upper envelope by right rectangles in u and v.
    erf = [(A(i)/1000).erf() for i in range(2600)]
    for j in range(101,1081):
        q = A(j)/1000
        flat = (-(q+A(".708"))**2).exp()/(1000*pi.sqrt())
        # Round H down in the subtracted integral.
        acc = A(0)
        for i in range(1,min(690,j)+1):
            t = A(i)/1000
            y = 1381-i
            integral = (min(708,y)-i)*flat+(erf[j+max(708,y)]-erf[j+708])/2
            acc += (A("1.10")*t).max(A(".76")-B*integral)
        acc += max(0,j-690)*A(".76")
        assert acc/1000 < B*I(A(j-1)/1000),j
    # From the six inversions to a common orientation.
    assert (c+5+A(1)/5)*(-A("12.5")).exp() < A(".00003")
    assert (A(".41")/A(2).sqrt()).erfc()/2 > A(".34")
    assert phi(".41") < A(".367")
    assert c*A(".75")*A(".33")*A(".67") > A(".263")
    assert A(".82")*A(".0779")+A(".00006") < A(".064")
    assert A(".135")-c*A(".064")*A(".367") > 0
    k = A(3).sqrt()/2
    assert A(".135")/k > A(".155")
    assert (k*A(".1835")-A(".135"))/(A("1.5")-c*k*A(".1835")) < A(".020")
    assert k*A(".367")+A("1.5")*A(".020")*(A(".367")/A(".155")-2) < 2*A(".263")-3*A(".064")
    assert A("1.5")-c*k*A(".367")-c*A(".064")*A(".367")/A(".155") > 0
    assert 2*f*A(14).sqrt()*A(".026")/(1-g*g/4)**A("1.5") < A(".0779")
    assert 6*f*A(14).sqrt() < 116*A(".0779")
    print("Paired orientation checks passed")


def forward():
    # Initial left average and the contribution from widths up to sqrt(3) L.
    L = A("1.6")
    assert 1/(4*pi*A(".04")) < 2
    assert A("4.68")*(1+L/1300).sqrt()+A("2.5")*(A(2)/1300).sqrt()+A("4.68") < A("9.6")
    assert 2*A("17.3")+20 < 56
    assert A("2.5")*(1+A(".508")+7*A(".18")**2).sqrt() < A("3.3")
    assert (A(".508")+7*A(".18")**2) < 1

    # SSP2 weight on the physical support, for e(Q+32) <= .00130.
    d = A(".00130")
    a = 1-g*g/4
    u = A("6.32")
    assert A("6.31")/a < u and 1/a < A("1.001")
    assert (u*d).exp() < A("1.01")
    assert ((u+d/a)**2+1/a)*(u*d).exp() < 43
    assert 1-A("1.5")*u*d-22*d*d > A(".987")
    assert 43*((pi/2).sqrt()+1/A(2600))+A(".6")*A("6.4") < 60
    assert (A("6.31")+d/2+A(".01"))*(A("6.33")*d).exp() < A("6.4")
    assert 8*pi*50000**2*((-A("60.5")).exp()+A(130-512).exp()) < A("1e-14")
    assert 2*f*u < A("5.05") and 19*u < 121 and 60*d < A(".079")
    assert A(3).sqrt()-1 < A(".74")

    for Q, cap in [(A(1300),A("12.4")),(A(20000),A("11.6"))]:
        for i in range(1,1801):
            x,z = A(i-1)/10000,A(i)/10000
            l = A(".508")+7*z*z
            d = l+L/Q
            b = (145+1500*z)/Q
            U = d*b+A("4.68")*(d**3/3).sqrt()+A("17.3")*d*z
            den = 2*A(3).sqrt()-A("4.68")*A(3).sqrt()*z/(2*(A(".508")+7*x*x).sqrt())
            assert den > 0
            linear = b+A("4.68")*(3*d).sqrt()/2+A("17.3")*z
            P = 2*(U+linear**2*z/den+(A("3.3")+10*z+L*(A("9.6")+56*z))/Q)
            N = 2*U+14*z+(A(40).sqrt()/2+30*z)/Q
            M = P.max(N)
            cost = (A("5.05")*(A(".74")*M+A(".26")*N)+A(".6")*M
                    +121/Q+A(".079")*(A("3.2")+165*z))
            if i <= 200:
                assert cost < cap+195*x
            if i <= 300:
                assert cost < cap+210*x
            if not cost < cap+355*x:
                assert x > 0 and (A("5.05")/A(3).sqrt()+A(".4")+A(".079"))*pi/x+121/Q < cap+355*x
        assert (A("5.05")/A(3).sqrt()+A(".4")+A(".079"))*pi/z+121/Q < cap+355*z
        print("Signed bound for Q >=", Q, "passed through .18 and on the tail")


def lower_cut():
    # Outward displacement starting at radii 24 and 62.
    for t, M in [(24, ".50"), (62, ".434"), (200, ".411")]:
        assert f+2/A(t)+A(".0001")*A(24).sqrt() < A(M)
        assert 2*A(3).sqrt()*(-A(t)**2/16).exp() < A(".0001")
    def slope(D, l, u, t, M):
        return (A(D)*A(l)-A(".6")*A(t)*A(u)*pi.sqrt())/(6*A(u)*A(M))
    assert (2*A(".51")*10*10).sqrt()-10*A(".51") > 4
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
    assert 2*A("1.2")*2*f*5/A(".037") < 300


def search():
    R = A("12.4")*b+1000
    assert A("6.6")*g*(6*b+1000) < A(".041")
    assert A(".041").cosh() < A("1.001") and A(".6")*A(".041").exp() < A(".63")
    assert g*(6*b+1100) < A(".0062")
    x = A("6.4")*g*(R+40)+A(".0001")
    assert (-x).exp() > A(".931") and x.exp() < A("1.074")
    slope = (A("1.36")*A(".931")-A(".6")*g*(R+40)*A("1.074")*pi.sqrt())/(6*A("1.074")*A(".411"))
    assert slope*(1-A(200)/(6*b)) > A(".46")
    assert (A(".931")*A("1.36")*A(".46")-A(".6")*g*(R+40)*A("1.074")*pi)/3 > A(".185")
    assert A(".001")+A("1.074")*(3*A(".038")+2*pi*(1+A(20)/(6*b))*A(".009")) < A(".185")
    assert A(".038")*(1-A(20)/b)/(1+A(20)/b)*(1-2*phi(8)/8) > A(".037")
    d = A("6.6")*g*R
    assert (A("6.31")*g*R*(1+A(20)/2900)).exp()-1 < d < A(".074")
    assert A(".6")*A(".074").exp() < A(".65")
    assert A(".074").cosh() < A("1.003")
    c = A("6.4")
    for radius, cosh, mass, limit in [(R,"1.003",".65","3.545"),(6*b+1000,"1.001",".63","3.45")]:
        den = 1-c*g*(radius+16)
        assert (2*f*4*pi/3*A(cosh)+A(mass)*pi*g*radius+A("1e-99")
                - c*g*(3*f*radius-660))/den < A(limit)
    den = 1-c*g*(R+16)
    assert 8*pi*R**2*A(130-512).exp() < A("1e-100")
    assert 8*pi*R**2*A(-200).exp() < A("1e-40")
    assert A("3.545")*A("2.4") < A("8.52")
    assert (A("3.545")*(b+40)+A("1e-40"))/(2*f*b) < A("4.46")
    assert A("1.001")**2*(f*A("8.52")+A("4.46")/4) < A("5.3")
    for gamma, C in [(".0025",790),(".017",120),(".12",17)]:
        assert A("1.001")*f*A("1.2")*2*f*5/A(gamma) < C
    low, high, mid, w = A("4.55")*b, A("12.4")*b, 6*b, A("1.26")*b
    assert 660/(2*f)+120+A(".01")+300*A("12.4").log() < 2000
    assert A("1.46")*high+2000-A(".966")*(low-w-A("5.3")*low/530) < A("1.974")*(high-low-A("5.3")*high/960)
    assert 5*(1-2*A(".0025")) > 3+A("1.974")
    assert (2*f*(A("3.465")*low+80)+3501)/low < A("2.85")
    assert ((A("6.6")+c*(1+16/low))*A("2.85")+A(".65")*pi-c*(3*f-660/low))/den < 35
    assert 70*g/(2*f) > 300/low**2
    def cost(q,t):
        return A(".465")*q+80+(3501+35*g*q*q)/(2*f)+1600+300*(q/t).log()
    for q in [mid,high]:
        assert cost(q,w) < A("1.974")*(q-low-200-A("5.3")*q/960) + A(".966")*(low-w-A("5.3")*low/530)
    for q in [low,mid]:
        assert cost(q,w) < A(".966")*(q-w-200-A("5.3")*q/530)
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
    assert A("1.005")**2*(f*21*A("8.34")+A("4.46")/4) < 74
    assert (A("6.3")+2*b*g)/(1-g*g/4) < A("6.31")
    P = A("6.31")
    assert ((P*g/2)**2/2).exp()*(1+(P*g/2)**2/2) < 1+20*g*g
    assert 3*(A(".041").exp()/2+20*A("1.05")/(P*4000)**2) < A("1.61")
    assert (1+A(16)/4000)**2/(2*(1-g*g/4)) < A(".51")
    assert extra(mid,650)+1600+300*(mid/w).log() < A(".96")*(2*b-w-200-A("5.3")*2*b/530)
    assert extra(2*b+50,650)+1600+300*((2*b+50)/b).log() < A(".76")*(w-b-200-A("5.3")*w/89)
    assert extra(w,106) < 660
    assert (1-187/(a-20))*A("1.011") > 1
    K = A("1.011")*(2*f*660+661+450*((b+20)/(a-20)).log())
    assert A(".999")*(A(".04")*(a-20)-9)-8*f > 700
    assert 4*f/700 < A(".003")
    assert A("2.53")*(a-20)/(A(".04")*(a-20)-48) < 106
    J = (1+40/a)**2*(6*f+K/(b-a))
    D = (1+106/(a-20))*(A("2.003")*J-A("1.003")*(6*f-A("2e-12")))+A("1e-27")-6*f
    print("Sorting excess", D)
    assert D < A(".239") and 3*D.sqrt()+4*pi*b*A(-400).exp() < A("1.47")
    assert 2*A("1.26")*A("1.47")+1 < 8
    D0 = ((660+2*f*60+8)/(2*f*a)
          +(c*(1+16/a)*6*f-c*(3*f-660/a)+A(".63")*pi
            +A("6.6")*(2*f*60+7)/a)*g*b/(2*f)+A("1.61")*(P*g*b)**2)
    w0 = A(".64")
    assert D0+A("1.5")*P*g*b*w0 < w0*w0/6
    assert 1+w0 < 2*A(".60").cos()
    # Interior marks, charging the local mismatch
    assert A("1.20")*a-240 > 21400
    assert 48*A("1.47")/21400 < A(".0035")
    assert 2*(A(".0035") + 6*pi*(b+40)*phi(24)/24) < 106*A("2.3")/(a-20)
    assert (1+106/(a-20))*A("2.3")+A("1e-27") < 6*f
    assert 2*(a-20)*(A(21)/(2*(a+40))).sin() > 20
    z = A(".30")
    assert D0+3*P*g*b*z < A(".75")*z*z
    assert (1+20/a)/(1-20/a)/((1-20/a)**2-z*z).sqrt() < A("1.005")/(1-z*z).sqrt()
    assert (1+40/a)/(1-20/a)/((1-20/a)**2-z*z).sqrt() < A("1.006")/(1-z*z).sqrt()
    assert A("1.006")*20*z/(1-z*z).sqrt() < 7
    delta = A("1.005")*f*(A(3)/2).sqrt()*z/(1-z*z).sqrt()
    u = (A(".239")/A("1.4")).sqrt()
    assert (u+delta)*A(".5")+A(".239")/(4*A(".87")) < A(".87")/A("2.8")+A(".87")*delta/(A("1.4")*u)
    I = u*u/2+2*u*delta+A(".0035")**2+A("1e-27")
    print("Signed mixed integral below", I)
    assert I < A(".215")


    assert A(".7")*phi(".7")-A(".075")*f > A(".15")
    assert 25+A("12.1") < 45
    assert phi(".58")-A(".15")*phi(1) > A(".30")
    assert 2/A(".30") < A("6.67") and 1/A(".30") < A("3.34")
    assert A(20)/50**2 < A(".0081")
    assert A(3)/24**2 < A(".0053")
    assert 2*f*A("6.6") < A("5.3") and 2*f*A("3.75") < 3


def refits():
    assert A(".96")*a > spacing
    rows = [
        ("1.30",".155",".18",".036"),
        ("1.18",".121",".14",".026",".594",".725",".777",".45",".107",".56"),
        (".884",".133",".154",".03",".606",".77",".802",".45",".05",".53"),
        (".852",".10",".116",".032",".55",".79",".826",".42",".03",".53"),
        (".856",".10",".116",".049",".55",".79",".826",".42",".02",".53"),
        (".846",".19",".22",".09")]
    terminal = []
    for base in range(18100,32800,100):
        lo, hi = A(base), A(base+100)
        force = A("4.04")*A(".215")
        scale = A(1)
        for j, row in enumerate(rows):
            q, width, off, rad, *rest = map(A, row)
            q /= scale
            assert lo*q > 1300 and hi*q < 50000
            t = g*hi*q
            coeff = A("11.6") if lo*q >= 20000 else A("12.4")
            p = t*coeff*q.sqrt()
            C = (force+A("1e-14"))/lo
            assert g*(hi*q+32) < A(".00130")
            R = A(".987")-355*t
            assert R > 0
            E = (p/2+(p*p/4+R*C).sqrt())/R
            assert E**2 < A(".0009")*q
            R = A(".987")-210*t
            E = (p/2+(p*p/4+R*C).sqrt())/R
            assert E**2 < A(".0004")*q
            R = A(".987")-195*t
            E = (p/2+(p*p/4+R*C).sqrt())/R
            height = (145*E/(q.sqrt()*lo)+1500*E**2/(q*lo)
                      +(A(".511")*q).sqrt()*A("4.68")*E+A("17.3")*E**2
                      +A("2.5")*(A(".00008")/lo).sqrt()+A(".00080"))
            assert (width*A(3).sqrt()/2-rad)*lo > 1
            assert height+rad < width*A(3).sqrt()/2
            assert 2*rad < width and 2*width/A(3).sqrt() < off
            observation = ".91" if j == 5 else ".95" if j == 4 else ".96"
            assert Fraction(row[3])+Fraction(observation) <= 1
            assert rad*hi*g < A(".0004")
            t = rad*lo
            assert t > 55
            alpha = A(".008") if t < 80 else (A(".51")*(1-62/t))**2
            if t > 72: alpha = alpha.max(((4+A(".51")*(t-62))/t)**2)
            assert 2*rad*(12500/lo+7)*E**2+4*(40*rad).sqrt()*E/lo < alpha*rad**2
            if j == 0:
                assert 1+Fraction(row[2]) == Fraction(rows[1][0])
                continue
            if j == 5:
                terminal.append(E*hi.sqrt())
                assert off*2+A(6)/lo < A(".91")
                assert E*hi.sqrt() < A(".08804")
                assert (A(".91")-off)*A(3).sqrt()/2 > width
                break
            L, U, cap, scale, motion, forward = rest
            assert Fraction(row[6])+Fraction(row[8]) == Fraction(rows[j+1][0])
            obs = A(".95") if j == 4 else A(".96")
            assert cap+off+11/lo < obs and L-off > scale and 2*off < A(".91")*scale
            if j == 1:
                assert 50*E < 1 and 2*width*lo > 1
                assert ((U+11/lo)**2+(3*width)**2).sqrt()+off < A(".96")
                c0 = A("4.68")*(q-L).sqrt()+A("17.3")*E+A(6250).sqrt()/lo+10000*E/lo+45/lo
                D = U-L-A(".0144")-134*E**2
                c = (A("6.67")/D).sqrt()+A("5.3")+A("3.34")*E/D
                assert c0/L < A("6.6")
            else:
                assert (L-A(rows[j-1][-1]))*lo > 14
                c0 = ((q-L)/A(".38")).sqrt()+A("3.2")*E+A(2700).sqrt()/lo+1100*E/lo+A("6.1")/lo
                D = U-L-A(".022")-134*E**2
                c = (A("6.67")/D).sqrt()+3+A("3.34")*E/D
                assert c0/L < A("3.75")
            assert D > 0
            assert (A(2)*(1+(U-L)**2/(4*L*L))).sqrt() < A("1.46")
            assert A("1.46")*c0*E < motion
            turn = (A("6.6") if j == 1 else A("3.75"))*E
            r = (cap+(U-L)/A(3).sqrt())/L
            assert forward*scale-width > c0*E*r
            assert forward*scale-width > c0*E*(2/A(3).sqrt()+r/3)
            assert L-11/lo > motion+turn and L-11/lo > width
            assert ((cap-11/lo)**2-U**2).sqrt() > motion+turn
            assert ((cap-11/lo)**2-U**2).sqrt() > width
            force = A("3.03")*c*c*E*E
            lo, hi = lo*scale, hi*scale
    print("Maximum terminal root bound", max(terminal, key=float))
    assert A(".08804")**2 < A(".026")


def depth():
    u,L = g,A("4.1e-6")
    # Relative Gaussian density, measured at the first endpoint.
    assert 4*u/(2*(1-u*u)) < A(".0001")
    assert (4*3*u+10*u*u)/(1-u*u) < A("1e-6")
    assert (A("1e-6").exp()*(f+A(".01")+A(".0009")+A(".0001"))) < A(".411")
    # At t<=.20 the coefficients are positive even at the last radius.
    assert A("1.36")*(-A("1.5")*A(".68")).exp()-A(".12")*pi.sqrt()*A(".34").exp() > 0
    # Uniform loss in the lower Riemann integral from deletion of [0,5000e].
    assert A("1.36")*(5000*u+A(".0000015")*A(".2")) < A(".00020")
    # Columns are upper radius, test ball radius, depth ceiling.
    rows = [
        (20, 6, ".105"), (130, 8, ".13"), (170, 10, ".159"),
        (200, 10, ".21"), (240, 15, ".31"), (270, 20, ".48"),
        (300, 20, ".90"), (315, 20, "1.37"), (326, 20, "1.94"),
        (329, 20, "2.14"),
    ]
    last = A(0)
    center, radius = A("1.85"), A("1.4301")
    for end, b, d in rows:
        R, b, d = A(end)/100, A(b)/100, A(d)
        w = b*(R+b/2)
        assert w+A(".000001") < A(".68")
        q = A("1.5")*w
        root = (A("1.36")*b*(1-(-q).exp())/q-A(".00020")-
                A(".3")*pi.sqrt()*b*b*((w+A(".000001"))/2).exp())/(6*A(".411"))
        cost = root**2*(d-b)*(-R**2/2).exp()/(2*pi)
        assert root > 0 and cost > L, (end, cost)
        # At |x|>=.139 the third label cannot occur in this wedge.
        assert last.max(A(".139"))*(A(3).sqrt()/2-A(".01")) > d
        if end == 130:
            assert center*(A(3).sqrt()/2-A(".01"))-radius > d
        if end > 130:
            assert last**2 > center**2-radius**2
            angle = ((last**2+center**2-radius**2)/(2*center*last)).acos()
            dist = last*(pi/3-A(".01")-angle).sin()
            assert dist > d, (last, dist, d)
        last = R
    r = 1-u*u
    assert A("1.85")/r+A("1.43") < A("3.29")
    b = A("1.43")
    assert b**3+3*b+9/b+15/b**3 < 28 and 96/b**4 < 80
    assert 3*(A("1.5")-(-A(".431")**2/(1+r)).exp())/(2*pi*r) < A(".285")
    assert f*(b-1/b)-6*u*u-160*u**3 > A(".285")
    assert A("3.29")*r-2 > 1 and A(".14")*r-3*u > A(".139")
    print("Ten depth bounds and the three pure directions passed")


def projection():
    def sin(d):
        return (d*pi/180).sin()

    def cos(d):
        return (d*pi/180).cos()

    tau = A(".0105")
    assert A(".48")**2*spacing*g < tau**2
    r = A(".18")
    assert r*spacing > 3100 and 2*r*tau < A(".0038")
    assert sin(22) > 2*r
    assert cos(38)**2*sin(16) > cos(52)*cos(66)*sin(14)
    assert 2*(cos(52)*cos(66)).sqrt()*(A(".23")*sin(14)).sqrt()*r > A(".042")
    h = (sin(68)+r+r*cos(74))/sin(74)
    assert h*h+r*r < A("1.22")**2
    assert A("6.15")+A("1.22")*2*tau < A("6.20")
    assert A(".1")+A("1.22")*A(".2") < A(".35")
    assert (-A("6.4")*A("1.22")*2*tau).exp() > A(".84")
    assert (-A(".35")*A("1.22")*A(".2")).exp() > A(".84")
    pair = 15*(A("1.22")**2+A(".125"))/(A(".84")*A(".042"))
    print("Paired charge", pair)
    assert pair < 690
    for radius, l, u, alpha, k, units in [
            (".0038", ".975", "1.025", ".23", "6.4", 3100),
            (".036", ".985", "1.015", ".23", ".4", 3100),
            (".0105", ".934", "1.070", ".21", "6.4", 12000),
            (".04", ".78", "1.28", ".10", 6, 100000)]:
        t, l, u, k = map(A, (radius, l, u, k))
        assert (-k*t-A(".000001")).exp() > l and (k*t+A(".00001")).exp() < u
        slope = (l*A("1.36")-A(".6")*t*u*pi.sqrt())/(6*u*A(".411"))
        assert (slope*(1-A(200)/units))**2 > A(alpha)
    assert (A(".51")*(1-A(62)/100))**2 > A(".036")
    assert A(".48")*(spacing/g).sqrt() > 12000
    assert (-tau*A("6.4")).exp() > A(".93")
    assert (A(3).sqrt()/20-tau)*A(".2")*A(".93")*310*A(".48")**2 > 1
    assert (A("6.4")*spacing*g/2).exp() < A("1.003")
    assert 4*A("1.003")*(-A("6.14")**2/2).exp()/(pi*spacing**2*A("1e-8")) < A("4e-9")
    print("Total charge below 1000/d0")


def contact():
    P = 3*f/2
    assert 2*(8600+32) < spacing
    assert A(".99")*(6*f*8600-661) > 19600
    r = A(1, g*g)
    cross = 3/(4*pi*(1-r*r/4).sqrt()*f)*(A(1)/4-(r/2).asin()/(2*pi))
    k = (3*f**3-cross)/f**2
    assert 0 < k < A(".49") and 0 < cross < A(".116")
    assert 81*g+9*32 < 300
    assert 3*f*256*(256*g).exp()+300*cross/f**2 < 569
    t = A(".08")
    v = t*2*f/(1-t)
    assert A("1.5")*f/(1-t)*((1-2/pi)/2/(1-t)**2+2*v**2+v*f*(v/(1-t)+2*f+v)**2) < A(".18")
    feedback = 24*(A(".49")+570*g)*1000/spacing
    print("Feedback below", feedback)
    assert feedback < A(".68")
    for start, base, slack, rim, Y in [
            ("6.2", "3e-8", "1e-9", "4e-9", "4e-6"),
            ("8.9", "1.6e-14", "2e-15", "0", "9e-12")]:
        start, base, slack, rim, Y = map(A, (start, base, slack, rim, Y))
        seam = (-start**2/2).exp()
        assert (start+A(".01"))*seam+24*seam**2+A(".61")*(22*g*g+A("1e-55")) < base-slack
        lower = base-A(".49")*g*f**2 if start < 7 else slack
        eps = base+(A(".49")+570*g)*A(".48")/19600
        D = 200*eps/11
        for prev, t, coeff, bound in [(14*D, "1.17", ".23", 81), (81*eps, "2.2", ".61", 32), (32*eps, "3.5", ".77", 25), (25*eps, "4.15", ".80", 24)]:
            t = A(t)
            den = t-A(".09")*t*t
            assert A(".08")*2*f*seam < A(".01")*lower*den
            assert t*(2*P*prev).sqrt() < A(".08")
            assert 2*P-14*D-1/den > A(coeff)
            assert 1+(200/A(11)+A(".01"))/A(coeff) < bound
        assert 24*(base+570*g*g*f*f+(A(".49")+570*g)*rim) < Y*(1-feedback)
    assert (A("6.2")+1/A("6.2"))*(-A("6.2")**2/2).exp() < A("3e-8")
    assert Y*1000/spacing/A("9.99e-9") < density(".1")
    assert A(".096")*A(".10")*A(".04")**2*density("4.55") > Y
    assert A(".05")*A(".10")*A(".03")**2*density("1.03") > Y
    assert 2*Y/A(".14") < A(".036e-6") and density(".101") > A(".14")
    length = A(".000057")
    a1, a2 = A(0), A(0)
    for i in range(100):
        r = density(A(".101")+A(i+1)/100)
        a1 += 1/(100*r)
        a2 += (1-A(i)/100)**2/(100*r)
    assert a1 < A("8.01") and a2 < A("2.32")
    assert a2+(length+Y/density("1.101"))/density(".101") < A("2.33")
    assert (2*Y).sqrt()*(A("8.01").sqrt()+A("2.33").sqrt()) < A(".000057")
    assert 2*A(".0000605")/A(3).sqrt() < A(".00007")

    assert 2*phi(1)*((256*g*g/2)+A("3.21")**2/16).exp() < 1
    assert A(".26") < (A("3.21")/(2*pi))**2 and (32/(2*pi))**2 < 27
    assert (256*g*g/2).exp() < A("1.0001")
    assert 81/(2*(2-g*g)**2)+A(81)/8 < 22
    assert 2*phi(16)/16 < A("1e-55")
    assert A(".000057")+A("2.7e-6") < A(".0000605")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    orientation()
    forward()
    lower_cut()
    search()
    refits()
    depth()
    projection()
    contact()
    print("POI1–POI4 checks passed")
