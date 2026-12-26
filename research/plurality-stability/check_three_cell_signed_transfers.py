"""Directed scalar margins for STX1–STX4. Run with python-flint."""
from flint import arb as A, ctx

ctx.prec = 200
pi = A.pi()
f = 1/(2*pi).sqrt()
g, a, b = map(A, ("1e-10", "95000", "160000"))
cap, s, last = map(A, (".0036", ".53", "6000"))
spacing = A(90000)


def phi(x):
    return f * (-A(x)**2/2).exp()


def radial():
    assert 4*f*A(-32).exp() < A("1e-12")
    assert 1-2*f*A(-32).exp()/8 > A(".999")
    assert A(".999")*(A(".04")*(a-20)-9)-8*f > 3700
    assert 4*f/3700 < A(".001")
    assert A(".04")*(a-20) > 48
    assert A("2.53")*(a-20)/(A(".04")*(a-20)-48) < 106
    K = A(3075)
    avg = K/(b-a)
    assert avg < A(".048")
    J = (1+40/a)**2*(6*f+avg)
    D = (1+106/(a-20))*(A("2.001")*J-A("1.001")*(6*f-A("2e-12")))+A("1e-27")-6*f
    assert D < A(".102")
    assert 3*D.sqrt()+4*pi*b*A(-400).exp() < A(".96")
    print("Full radial excess below", D)


def pinning():
    assert 3*(A("1.5")-(-A(".431")**2/A("1.99")).exp())*A("1.001")/pi < A(".60")
    assert 2*A("9.1")*f + A(".005")*(pi/2).sqrt()+A(".61") < A("8")
    assert (A("9.01")*g*4*b).exp() < A("1.001")
    assert 2*g*b < A(".000033")
    assert 8*pi*(2*b)**2*(A(-200).exp()+A(130-512).exp()) < A("1e-50")
    d = A(".25")
    L = A("1.35")
    z = L*A(3).sqrt()
    assert pi*(z+d)/2*((z+d)*d).exp() < 24
    c = (-z*d-d*d/2).exp()
    assert c > A(".5") and 24*d*c/pi > 1
    M = ((pi/2).sqrt()*(A(2).sqrt()*L).erf()/8-L*(-2*L**2).exp()/4)/pi
    assert M > A(".046")
    assert 2*((2+L/last)**3/(3*M)).sqrt()+A(80).sqrt()/last < A("15.4")
    assert 2*(2+L/last)*24*L/(pi*M)+40 < 960
    z = A(3).sqrt()/2
    mass = ((1+z)/A(2).sqrt()).erf()-(z/A(2).sqrt()).erf()
    assert phi(".5")*mass > 1/A(9)
    assert 1/phi(".5") < 3 and 2*(z+2+2*f) < 8
    assert A(".54") < c
    assert (2*c/2).sqrt()+64*c*d/(2*pi) > 2
    assert 64*d*c/pi > 2
    assert 64*L/(pi*M) < 600
    assert pi*L/(4*pi*M) < 15 and 64/(4*pi*M) < 112
    assert 24/(4*pi*M) < 42 and 24*L/(pi*M) < 225
    print("Lag moment", M)


def annulus():
    R = 56*b+1000
    assert g*R < A(".001")
    assert (A("9.01")*g*R*(1+A(20)/2900)).exp()-1 < A("9.3")*g*R < A(".009")
    assert A(".6")*A(".009").exp() < A(".61")
    assert 4*pi*R**2*A(130-512).exp() < A("1e-100")
    assert 4*pi*R**2*A(-200).exp() < A("1e-40")
    d = A("9.3")*g*R
    assert (2*f*4*pi/3*(1+d)+A(".61")*pi*g*R)/(1-d) < A("3.405")
    assert A("9.3")*2*A("3.405")+A(".61")*pi < 68
    assert A("3.405")*A("2.4") < A("8.18")
    for q, bound in [(A(2900), "4.34"), (a, "4.27")]:
        assert (A("3.405")*(q+40)+A("1e-40"))/(2*f*q) < A(bound)
    assert 2*(3*A("8.18")+9*A("8.68"))/A(".15") < 1400
    assert 3000*2**12 > R and 9000+2*12*1400 < 45000
    assert 3000*2**8 > 4*b+100 and 9000+2*8*1400 < 32000
    for gamma, C in [(".01", 350), (".08", 46)]:
        assert A("1.001")*(f*(1+1/A(gamma))*A("8.18")+A("4.27")/4)*(1+100/a) < C

    def extra(q, T):
        return 80+(2*T+1+68*g*q*q)/(2*f)

    assert A("4.27")*56-42+45000/b < A("4.9")*(42-A(350)*56/18000)
    top = A("1.8")*b
    for q in [14*b, 56*b]:
        assert A("3.65")*q+extra(q, 18000)-3*top+45000 < A("3.92")*(q-top-200-350*q/16000)
    for high, low in [(56*b, 8*b), (8*b+50, 4*b)]:
        assert extra(high, 16000)+45120 < A(".92")*(low-top-200-350*low/16000)
    assert extra(4*b+50, 16000)+32120 < A(".84")*(top-b-200-46*top/450)
    assert g*(top+1000)*16 < A(".001")
    assert 6*f*187 < 450 and (1-187/(a-20))*A("1.003") > 1
    assert A("1.003")*(2*f*extra(top, 450)+1301+450*((b+20)/(a-20)).log()) < 3075
    deficit = (1300+2*f*60+8)/(2*f*a)+68*g*b/(2*f)
    assert 1+(6*deficit).sqrt() < A(2).sqrt()
    z = A(".161")
    assert deficit < A(".75")*z*z
    assert (1+20/a)/(1-20/a)/((1-20/a)**2-z*z).sqrt() < A("1.003")/(1-z*z).sqrt()
    assert 6*(A("1.003")*f)**2 < 1
    I = ((2*A(".102")/A("1.4")).sqrt()+z/(1-z*z).sqrt()+A("1e-30"))**2/2
    print("Signed mixed integral below", I)
    assert I < A(".15")


def chains():
    C, N = A(0), 1000
    for i in range(1, N+1):
        left, right = A(i-1)/N, A(i)/N
        weight = 2*sum(n*n*phi(n*left) for n in range(1, 21) if n*i > (n-1)*N)
        C += pi*weight**2*(2*right**2).exp()/N
        assert 24*weight*(2*right**2).exp() < 180
    assert C < 21
    assert 2*phi(".5")*phi(1)*6 > 1
    print("Integrated chain coefficient below", C)


def descent():
    R = A(".88")
    v = A(".87")
    assert A(".99")-8*960*v*g*b > R
    assert 8*A("15.4")*v**A("1.5")/R < 114
    assert g*last**A("1.5")*A("1e-8") > A("1e-48")
    for H in a, b:
        assert (A(".99")-8*960*g*H)*cap**2 > 8*A("15.4")*g*H*cap+A("4.04")*A(".15")/H
    assert A(".96")*a > spacing
    assert 2*A(".086")/A(3).sqrt() < A(".1")
    assert A(".635")-A(".1") > s and v+A(".103") < A(".978")
    assert (v-A(".003"))**2-A(".83")**2 > A(".23")**2
    assert 2*(A("6.2")+A(".83")*10)*cap/A(3).sqrt() < A(".068")
    assert v+A(".068") < A("1.85")*s
    assert A(".63")*s-A(".068")-10*cap > A(".086")
    assert A(".2") < A(".96")*s
    assert A(".635")*10 > A("6.2") and A(".635")*A("5.4") > A("3.4")
    assert A("10.8")*f < A("4.4") and 20*f < 8
    for base in range(95000, 160000, 500):
        lo, hi, E = A(base), A(base+500), cap
        for j in range(6):
            assert E < A(".00360001") and lo > 3970
            assert (A("7.4")/A(".046")).sqrt()*E+600*E**2+(A(".00012")/lo).sqrt()+A(".000448") < A(".064")
            t = A(".022")*lo
            assert t > 55
            alpha = A(".03") if t > 300 else A(".008")
            assert A(".044")*(250000/lo+20)*E**2+A(".88").sqrt()*E/lo < alpha*A(".022")**2
            if j == 5:
                assert E*hi.sqrt() < A(".03")
                break
            assert lo > 7490 and 20/lo < A(".003") and A(".005")*lo > 23 and lo*v > last
            assert (A("1.215")/A(".046")).sqrt()+225*E+A(15000).sqrt()/lo+42000*E/lo < A("6.2")
            assert (A("1.415")/A(".178")).sqrt()+27*E+A(44000).sqrt()/lo+44000*E/lo < A("3.4")
            D = A(".194")-(3240 if j == 0 else 1620)*E**2
            if j == 0:
                c = (40/D).sqrt()+(21/D).sqrt()+8+648*E/D
            else:
                c = (10/D).sqrt()+(A("4.14")/D).sqrt()+A("4.4")+103*E/D
            B = (A("3.03")/R).sqrt()*c
            T = 115*g*hi
            E = (T/2+(T*T/4+(B*E)**2/lo).sqrt())/s.sqrt()
            lo, hi = lo*s, hi*s
    assert 8*g+5 < 6 and A(".331")-A("-12.5").exp() > A(".33")
    assert 2*f*A(14).sqrt()*A(".03")**2/(1-g*g/4)**A("1.5") < A(".015")
    print("Five refits give terminal root below .03")


def density(x):
    return f*phi(x)


def contact():
    P = 3*f/2
    assert 2*(44900+32) < spacing
    assert A(".99")*(6*f*44900-1301) > 105000
    r = A(1, g*g)
    cross = 3/(4*pi*(1-r*r/4).sqrt()*f)*(A(1)/4-(r/2).asin()/(2*pi))
    k = (3*f**3-cross)/f**2
    assert 0 < k < A(".49") and 0 < cross < A(".116")
    assert 2*A(-128).exp() < A("1e-50")
    assert 81*g+9*32 < 300
    assert 3*f*256*(256*g).exp()+300*cross/f**2 < 999
    seam = (-A("8.9")**2/2).exp()
    assert A("8.91")*seam+24*seam**2+A(".61")*(10000*g*g+A("1e-55")) < A("1.3e-16")
    assert A(".031")*2*f*seam < A("1e-18")
    eps = A("2e-16")+(A(".49")+1000*g)*A(".48")/105000
    D = 200*eps/11
    for prev, t, coeff, bound in [(14*D, "1.1", ".21", 88), (88*eps, "1.9", ".588", 33),
                                  (33*eps, "2.7", ".739", 26), (26*eps, "3.6", ".824", 24)]:
        t = A(t)
        assert t*(2*P*prev).sqrt() < A(".031")
        assert 2*P-14*D-1/(t-A(".07")*t*t) > A(coeff)
        assert 1+(200/A(11)+A(".02"))/A(coeff) < bound
    assert A(".12")*spacing > 10000 and spacing*g < A(".008")
    assert A("8.90")-A("4.5")*A(".008") > A("8.86")
    rim = 20000*(-A("8.86")**2/2).exp()/spacing
    assert rim < A("3e-18")
    assert (-16*A("1.18")*A(".008")).exp() > A(".85")
    assert 2*33/(A(".85")*A(".021")) < 3700
    t = A(".00399")
    assert 2*t < A(".008") and t > 16000*g
    assert A(".9")*(A(3).sqrt()-1)*A(".20")*t**3*A("1.3e8") > 1
    debit = 3700/spacing+A("1.3e8")*g
    feedback = 24*(A(".49")+1000*g)*debit
    print("Feedback below", feedback)
    Y = A("2e-14")
    assert feedback < A(".65")
    assert 24*(A("2e-16")+1000*g*g*f*f+(A(".49")+1000*g)*rim) < Y*(1-feedback)
    assert (rim+Y*debit)/A("9.99e-12") < density(".1")
    for radius, l, u, alpha, k in [(".002", ".966", "1.035", ".25", 17),
                                    (".00399", ".93", "1.071", ".20", 17),
                                    (".04", ".78", "1.28", ".10", 6)]:
        t, l, u = map(A, (radius, l, u))
        assert (-k*t).exp() > l and (k*t+A(".00001")).exp() < u
        slope = (l*A("1.36")-A(".6")*t*u*pi.sqrt())/(6*u*A(".411"))
        assert (slope*(A(".98") if radius == ".002" else 1-200*g/t))**2 > A(alpha)
    assert A(".096")*A(".10")*A(".04")**2*density("4.55") > Y
    assert A(".05")*A(".13")*A(".03")**2*density("1.03") > Y
    assert A("2.5")*(A(3).sqrt()/2-A(".01"))-2 > A(".136")
    assert A("2.5")/(1-g*g/2)+2 < A("4.51")
    assert 10000*10**6 == 10**10
    assert 2*Y/A(".14") < A(".13e-6") and density(".101") > A(".14")
    length = A(".000059")
    a1, a2 = A(0), A(0)
    for i in range(100):
        r = density(A(".101")+A(i+1)/100)
        a1 += 1/(100*r)
        a2 += (1-A(i)/100)**2/(100*r)
    assert a1 < A("8.01") and a2 < A("2.32")
    assert a2+(length+Y/density("1.101"))/density(".101") < A("2.33")
    assert (2*Y).sqrt()*(a1.sqrt()+A("2.33").sqrt()) < length
    assert 2*A(".0000605")/A(3).sqrt() < A(".00007")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    radial()
    pinning()
    annulus()
    chains()
    descent()
    contact()
    print("STX1–STX4 margins passed")
