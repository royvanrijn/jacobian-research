"""Directed scalar margins for PSC1–PSC4, with python-flint."""
from flint import arb as A, ctx

ctx.prec = 200
pi = A.pi()
f = 1/(2*pi).sqrt()
g, a, b = map(A, ("1.5e-9", 38000, 59000))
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
    assert 136*g/(2*f) > 300/(A("5.3")*b)**2
    assert slope("1.36", ".966", "1.035", ".002", ".411")*(1-A(200)/3000) > A(".20").sqrt()
    assert (A(".966")*A("1.36")*A(".20").sqrt()-A(".6")*A(".002")*A("1.035")*pi)/3 > A(".19")
    assert A(".001")+A("1.021")*(3*A(".04")+2*pi*(1+A(20)/3000)*A(".009")) < A(".19")
    assert A(".04")*(1-A(20)/b)/(1+A(20)/b)*(1-2*phi(8)/8) > A(".038")
    assert 2*A("1.2")*2*f*5/A(".038") < 300


def search():
    R = 22*b+1000
    assert g*R < A(".002")
    d = A("9.3")*g*R
    assert (A("9.01")*g*R*(1+A(20)/2900)).exp()-1 < d < A(".019")
    assert A(".6")*A(".019").exp() < A(".62")
    assert (2*f*4*pi/3*(1+d)+A(".62")*pi*g*R+A("1e-99"))/(1-d) < A("3.473")
    assert A("9.3")*2*A("3.473")+A(".62")*pi < 68
    assert A("3.473")*A("2.4") < A("8.34")
    assert (A("3.473")*(b+40)+A("1e-40"))/(2*f*b) < A("4.36")
    assert 8*pi*R**2*A(130-512).exp() < A("1e-100")
    assert 8*pi*R**2*A(-200).exp() < A("1e-40")
    for gamma, C in [(".01", 365), (".05", 74), (".15", 29)]:
        assert A("1.001")*(f*(1+1/A(gamma))*A("8.34")+A("4.36")/4)*(1+100/b) < C

    def extra(q, T):
        return 80+(2*T+1+68*g*q*q)/(2*f)

    assert 2*A(3).sqrt() < A("3.465")
    assert 660/(2*f)+120+A(".01")+300*A(22).log() < 2000
    low = A("5.3")*b
    assert A("1.36")*22*b+2000 < A("1.89")*(22*b-low-365*22*b/12000)
    w = A("1.44")*b
    for q in [low, 22*b]:
        assert A(".465")*q+extra(q, 12000)+1600+300*(q/w).log() < A(".9")*(q-w-200-74*q/2000)
    for Q, L in [(22*b, 8*b), (8*b+50, 3*b), (3*b+50, 2*b)]:
        assert extra(Q, 2000)+1600+300*(Q/w).log() < A(".9")*(L-w-200-74*L/2000)
    assert extra(2*b+50, 2000)+1600+300*((2*b+50)/b).log() < A(".7")*(w-b-200-29*w/210)
    assert g*(w+1000)*16 < A(".003")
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
    deficit = (660+2*f*60+8)/(2*f*a)+68*g*b/(2*f)
    assert 1+(6*deficit).sqrt() < A("1.45") < 2*A(".75").cos()
    # interior marks, charging the local mismatch
    assert A("1.5")*a-240 > 56000
    assert 48*A("1.41")/56000 < A(".0013")
    assert 2*(A(".0013") + 6*pi*(b+40)*phi(24)/24) < 106*A("2.3")/(a-20)
    assert (1+106/(a-20))*A("2.3")+A("1e-27") < 6*f
    assert 2*(a-20)*(A(21)/(2*(a+40))).sin() > 20
    z = A(".205")
    assert deficit < A(".75")*z*z
    assert (1+20/a)/(1-20/a)/((1-20/a)**2-z*z).sqrt() < A("1.003")/(1-z*z).sqrt()
    assert (1+40/a)/(1-20/a)/((1-20/a)**2-z*z).sqrt() < A("1.004")/(1-z*z).sqrt()
    assert A("1.004")*20*z/(1-z*z).sqrt() < 5
    delta = A("1.003")*f*(A(3)/2).sqrt()*z/(1-z*z).sqrt()
    u = (A(".218")/A("1.4")).sqrt()
    assert (u+delta)*A(".5")+A(".218")/(4*A(".87")) < A(".87")/A("2.8")+A(".87")*delta/(A("1.4")*u)
    I = u*u/2+2*u*delta+A(".0013")**2+A("1e-27")
    print("Signed mixed integral below", I)
    assert I < A(".163")


def anchors():
    L, d = A("1.35"), A(".47")
    z = A(3).sqrt()*L
    c = (-z*d/2-d*d/6).exp()
    assert c > A(".5")
    u = ((z+d)*d).exp()
    assert pi*(u-u.sqrt())/d < A("12.2")
    assert pi/(d*c) < A("12.2")
    assert 2*pi*(2-c.sqrt())/c/d < 31
    M = ((pi/2).sqrt()*(A(2).sqrt()*L).erf()/8-L*(-2*L**2).exp()/4)/pi
    assert M > A(".046")
    for B, linear, local in [("12.2", 114, 22), ("31", 291, 55)]:
        assert A(B)*L/(pi*M) < linear and A(B)/(4*pi*M) < local
    Q = A(3000)
    assert A(3).sqrt()*A(".501")-(1-A(".501")**2).sqrt() > 6/Q
    assert 4*(1-A(-9).exp())/(2*pi.sqrt())*7 > 2*A(14).sqrt()
    ell = A(".52")+L/Q
    for t, c, d, B in [(".0007",102,4500,332),(".0001",55,1310,276)]:
        length = A(".019")-20*A(t)
        assert (A(10).sqrt()+A("1.01")*A(15).sqrt())/length.sqrt() < c
        assert A("1.01")*22/length < d
        H = c/Q+d*A(t).sqrt()/Q+(A(".52")/A(".046")).sqrt()+114*A(t).sqrt()
        assert 3*((ell**3/(3*A(".046"))).sqrt()+(ell*c+A(".75")*A(40).sqrt()+A("7.8").sqrt())/Q) < A("3.1")
        assert 3*(ell*(114+d/Q)+A(3).sqrt()*H*H/2+22/Q+14+150/Q) < B
    assert 2*((2+L/Q)**3/(3*M)).sqrt()+A(80).sqrt()/Q < A("15.4")
    assert 2*(2+L/Q)*114+40 < 500
    assert A("12.2")*180/24+468 < 560
    print("Lag moment", M)


def refits():
    assert (A("9.01")*g*4*b).exp() < A("1.004")
    assert A("9.01")*4*g*b < A(".004")
    assert 4*g*b*A("1.004") < A(".0009")
    assert A("9.01")*A("1.004") < A("9.1")
    assert 8*pi*(2*b)**2*A("-60.5").exp() < A("1e-14")
    assert A("9.1")*2*f+A(".005")*(pi/2).sqrt()+A(".61") < 8
    assert A(".96")*a > spacing
    assert 2*A(".096")/A(3).sqrt() < A(".111")
    assert A(".58")-A(".111") > s and A(".84")+A(".111")+A(".004") < A(".96")
    assert A(".836")**2-A(".80")**2 > A(".22")**2
    assert A(".222") < A(".96")*s
    assert A(".57")*s-A(".09")-8*A(".007") > A(".096")
    assert A(".09")+8*A(".007") < A(".22")
    assert A(".58")*8 > A("4.6") and A(".58")*6 > A("3.3")
    assert 12*f < A("4.8") and 16*f < A("6.4")
    for base in range(38000, 59000, 250):
        lo, hi = A(base), A(base+250)
        force = A("4.04")*A(".163")
        for j in range(5):
            q = A("1.21") if j == 0 else A(".93")/s
            assert lo*q > 3000
            x = (A(".0007")*q).sqrt()
            def residual(A1, A2, e):
                return (A(".99")-8*A(A2)*g*hi*q)*e**2-8*A(A1)*g*hi*q**A("1.5")*e
            assert residual("15.4", 500, x) > (force+A("1e-14"))/lo
            assert residual("3.1", 332,(A(".0001")*q).sqrt()) > (force+A("1e-14"))/lo
            R = A(".99")-8*276*g*hi*q
            p = 8*A("3.1")*g*hi*q**A("1.5")
            E = (p/2+(p*p/4+R*(force+A("1e-14"))/lo).sqrt())/R
            assert E < A(".007")
            height = 55*E/(q.sqrt()*lo)+1310*E**2/(q*lo)+(A(".52")*q/A(".046")).sqrt()*E+114*E**2+(A(".00045")/lo).sqrt()+A(".00066")
            assert height+A(".04") < A(".096")*A(3).sqrt()/2
            assert 2*A(".04") < A(".096")
            t = A(".04")*lo
            assert t > 55
            alpha = A(".008") if t < 130 else A(".06")
            if t >= 300:
                alpha = A(".15")
            assert A(".08")*(34000/lo+20)*E**2+A("1.6").sqrt()*E/lo < alpha*A(".04")**2, (base,j,t,E,alpha)
            if j == 4:
                assert E*hi.sqrt() < A(".067")
                break
            assert lo > 3400 and 11/lo < A(".004") and A(".01")*lo > 23
            if j == 0:
                assert ((q-A(".58"))/A(".046")).sqrt()+114*E+A(15000).sqrt()/lo+22000*E/lo < A("4.6")
            else:
                assert ((q-A(".58"))/A(".178")).sqrt()+27*E+A(44000).sqrt()/lo+44000*E/lo < A("3.3")
            assert 2*(A("4.6")+A(".8")*8)*E/A(3).sqrt() < A(".09")
            D = A(".219")-(1800 if j == 0 else 900)*E**2
            assert D > 0
            if j == 0:
                c = (40/D).sqrt()+(21/D).sqrt()+A("6.4")+560*E/D
            else:
                c = (10/D).sqrt()+(A("4.14")/D).sqrt()+A("4.8")+103*E/D
            force = A("3.03")*c*c*E*E
            lo, hi = lo*s, hi*s
    assert (A(".51")*(1-A(62)/300))**2 > A(".15")
    assert (A(".51")*(1-A(62)/130))**2 > A(".06")
    assert 2*f*A(14).sqrt()*A(".067")**2/(1-g*g/4)**A("1.5") < A(".015")
    print("Four refits give terminal root below .067")


def nearest():
    assert A(".36")*spacing*g < A(".0045")**2
    assert A(".12")*spacing > 4300
    assert A("8.85")+A("1.18")*A(".009") < A("8.90")
    assert A(".1")+A("1.18")*A(".2") < A(".34")
    assert (-A(10)*A("1.18")*A(".009")).exp() > A(".89")
    assert (-A(".34")*A("1.18")*A(".2")).exp() > A(".89")
    assert 12*A("1.68")**2/(A(".89")*A(".021")) < 1820
    for radius, l, u, alpha, k, units in [
            (".00108", ".988", "1.012", ".25", 10, 4300),
            (".024", ".99", "1.01", ".25", ".4", 4300),
            (".0045", ".955", "1.047", ".2", 10, 90000),
            (".04", ".78", "1.28", ".10", 6, 100000)]:
        t, l, u, k = map(A, (radius, l, u, k))
        assert (-k*t).exp() > l and (k*t+A(".00001")).exp() < u
        slope = (l*A("1.36")-A(".6")*t*u*pi.sqrt())/(6*u*A(".411"))
        assert (slope*(1-A(200)/units))**2 > A(alpha)
    assert (A(".54")*(1-A(200)/660))**2 > A(".14")
    assert A(".6")*(spacing/g).sqrt() > 90000
    assert (A(".002")*10).exp() < A("1.021")
    assert (A(3).sqrt()/20-A(".0045"))*A(".2")*A(".95")*200*A(".36") > 1
    assert (10*spacing*g/2).exp() < A("1.001")
    assert 4*A("1.001")*(-A("8.84")**2/2).exp()/(pi*spacing**2*A("5e-10")) < A("1e-16")
    print("Nearest-neighbor charge below 2020/d0")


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
    seam = (-A("8.9")**2/2).exp()
    assert A("8.91")*seam+24*seam**2+A(".61")*(10000*g*g+A("1e-55")) < A("1.5e-14")
    assert A(".08")*2*f*seam < A("1e-18")
    eps = A("1.6e-14")+(A(".49")+1000*g)*A(".48")/41500
    D = 200*eps/11
    t = A(".08")
    v = t*2*f/(1-t)
    assert A("1.5")*f/(1-t)*((1-2/pi)/2/(1-t)**2+2*v**2+v*f*(v/(1-t)+2*f+v)**2) < A(".18")
    for prev, t, coeff, bound in [(14*D, "1.8", ".52", 36), (36*eps, "4.5", ".82", 24)]:
        t = A(t)
        assert t*(2*P*prev).sqrt() < A(".08")
        assert 2*P-14*D-1/(t-A(".09")*t*t) > A(coeff)
        assert 1+(200/A(11)+A(".01"))/A(coeff) < bound
    feedback = 24*(A(".49")+1000*g)*2020/spacing
    print("Feedback below", feedback)
    Y = A("1.3e-12")
    assert feedback < A(".67")
    assert 24*(A("1.6e-14")+1000*g*g*f*f+(A(".49")+1000*g)*A("1e-16")) < Y*(1-feedback)
    assert (A("1e-16")+Y*2020/spacing)/A("4.99e-10") < density(".1")
    assert A(".096")*A(".10")*A(".04")**2*density("4.55") > Y
    assert A(".05")*A(".10")*A(".03")**2*density("1.03") > Y
    assert A("2.5")*(A(3).sqrt()/2-A(".01"))-2 > A(".136")
    assert A("2.5")/(1-g*g/2)+2 < A("4.51")
    assert 2*Y/A(".14") < A(".07e-6") and density(".101") > A(".14")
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
    print("PSC1–PSC4 margins passed")
