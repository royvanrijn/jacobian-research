"""Directed margins for the integrated-lag comparison IL1–IL3 (python-flint)."""
from flint import arb as A, ctx

ctx.prec = 200
pi = A.pi()
f = 1 / (2*pi).sqrt()
g, a, b = map(A, ("4e-19", "2.4e10", "2.1e11"))
minimum = A("1.3e6")
shrink = A(".46")
end = shrink*minimum
cap = A(".00062")
q = A("2.05")


def phi(x):
    return f * (-A(x)**2/2).exp()


def lags():
    rt = A(3).sqrt()
    assert A("-.32").exp()/pi > A(".23")
    assert 2*phi(1)*phi(2)*A(".1") > 1/A(400)
    w = 6*phi(1)*phi(rt*A("1.1"))*A(".1")
    assert w > A(".0094")
    assert (5+rt)/w < 740
    assert 1/(phi(1)*phi(A("6.5").sqrt())/2) < 740
    d = A("2.5")/rt-1
    assert (2*rt+(rt+A(".25"))/d)/(6*phi(1)*phi(rt*A("1.2"))*A(".2")) < 740
    assert 1/(phi(1)*phi(".125")/4) < 740
    assert A(".23")*A(-2).exp() > 1/A(33)
    # Integral of t^2 k(t) and maximum of t k(t)
    M = A(".23")*((pi/2).sqrt()*A(2).sqrt().erf()/2-A(-2).exp())/4
    assert M > A(".0265")
    assert A(".115")*A("-.5").exp()/M < A("2.7")
    assert A(".23")/4/M < A("2.2")
    assert 740*A("2.7") <= 2000 and 740*A("2.2") <= 1700
    assert 2*33*A("2.2") < 146
    print("Lag moment", M)


def sorting():
    assert phi(A(2).sqrt()/2)*A(2).sqrt() > 1/A(3)
    # At E = 1/20 the terms 10 sqrt(E) and sqrt(5) coincide.
    assert 10**2 == 20*5
    assert A(".04")**2*20 < 3*A(".25")**2
    for lag, cutoff, height, cost, bound in [
        (".5", "1.5", "1", 20, 1600), (".3", "1", ".04", 3, 104)
    ]:
        l, m, p = map(A, (lag, cutoff, height))
        coef = 2*cost*A(2).sqrt()*(m*m).exp()/phi(l)
        assert coef < 2*l*bound
        assert 4*p*p*123 < 2*l*bound*(m-l*A(3).sqrt())**2
        assert 4*p*p*90 < 2*l*bound
    assert 2*(2*(2+1/end)**3/(3*A(".0265"))).sqrt()+A(6400).sqrt()/end < A("28.5")
    assert 2*(2+1/end)*2000+3200 < 11400
    print("Sorting thresholds and integrated area passed")


def launch():
    top = A("4.32e13")
    R = top + 1000
    assert (A("15.51")*g*R*(1+20/a)).exp()-1 < 16*g*R
    assert (A("15.51")*g*4*b).exp() < A("1.01")
    assert 2*b*g < A("2e-5")
    assert 4*pi*R**2*A(130-512).exp() < A("1e-100")
    assert 4*pi*R**2*A(-200).exp() < A("1e-40")
    assert 8*pi*(2*b)**2*(A(-200).exp()+A(130-512).exp()) < A("1e-50")
    assert (2*f*4*pi/3*(1+16*g*R)+A("1.6")*pi*g*R)/(1-16*g*R) < A("3.35")
    assert A("3.35")/(2*f)*(1+40/a) < A("4.21")
    for gamma,K in [(".01",350),(".035",98)]:
        assert A("1.001")*(f*(1/A(gamma)+1)*A("8.05")+A("4.21")/4)*(1+100/a)<K
    assert A("4.21")*12/11 + A(350)*12/11/A("1e8")*5 < A("4.9")
    assert (2*f*80+2*A("1e8")+1)/(2*f*b)+120*g*R/(2*f) < A(".005")
    assert A("3.655")/(1-(b+200)/A("3.6e12"))+A(".00001") < A("3.92")
    assert A("3.005")*(1+140/b)+A("3.92")*350*R/A("1e8")/b < A("3.01")
    assert A("3.01")/A("3.72")+A(98)/1350 < 1-a/b
    assert 2*phi(1)**2 > A(".1")
    assert 10*(2+1/end)**3 < 81 and 30*(2+1/end) < 61
    loss = 120*g*b+5900/a
    assert ((81*loss).sqrt()+61*loss) < A(".26")*A(".35")**2
    assert 2*((81*loss).sqrt()+61*loss) < A(".26")*A(".9")**2
    assert A("4.04")*1430+A("1e-49") < 5800
    for H in (a,b):
        assert (A(".99")-70*11400*g*2*H)*cap**2 > (
            70*A("28.5")*g*2**A("1.5")*H*cap+5800/H)
    print("Initial radius and cut comparison passed")


def step():
    l, u, v, box = map(A, (".54", ".805", ".89", ".93"))
    sector, offset, shift = map(A, (".055", ".064", ".031"))
    t = A("5e-6")
    error = (4*q/A(".0265")).sqrt()*cap + 2000*cap**2 + (146*t/end).sqrt()+1700*t
    assert error+A(".03") < sector
    assert A(".03")*end > 16000
    assert A(".06")*(1/t/end+1600)*cap**2+(1600*A(".06")/end).sqrt()*cap < A(".26")*A(".03")**2
    assert 2*sector/A(3).sqrt() < offset
    assert 2*offset < A(".96")*shrink
    assert (2*(1+q)/A(".0265")).sqrt()+2000*cap+A(146000).sqrt()/end+1700000*cap/end < 17
    assert 17/l < 32
    assert 2*(17+u*32)*cap/A(3).sqrt() < shift
    assert box/shrink < q and v+shift < box
    assert l-offset > shrink and v+offset+A(".0001") < A(".97")
    assert 20/end < A(".0001")
    assert (v-A(".001"))**2-u**2 > A(".35")**2
    assert shift+32*cap < A(".35") and l-A(".0001") > sector
    C = 2*sum(A(i)**3*phi(i-1) for i in range(1,21))
    assert 33*C < 271 and 740*C < 6100 and 64*f < 26
    den = A(".99")-70*11400*box*b*g
    assert den > A(".92")
    assert 70*A("28.5")*box**A("1.5")/den+A("1e-24")/(g*minimum**A("1.5")) < 2300
    for E, D, cost, first, second in [(cap, ".065", 1700, 12800, 28800),
                                      (A("4e-6"), ".26", 180, 208, 68800)]:
        D=A(D)
        assert u-l-161*3200*E**2-A(".001") > D
        debit = ((first/D).sqrt()+(second+6100)*E/D+(271/D).sqrt()+26)
        assert (A("4.04")*3/(4*den)).sqrt()*debit < cost
    assert cap < 80000*g*a
    assert 80000*g*A("1e8") < A("4e-6")
    assert (2300*g*b+1700*cap/A("1e8").sqrt())/shrink.sqrt() < cap
    for K, radius in [(1700, A("1e8")),(180,minimum)]:
        assert 2300+K*80000/radius.sqrt() < 80000*shrink**A("1.5")
    assert 80000*g*minimum**A("1.5") < A(".000048")
    assert A(".96")*a > A("1e10")
    assert 1000*g < A("1e-15")
    print("Induction passed, terminal root energy below",80000*g*minimum**A("1.5"))


def contact():
    # Adapt STT2's disk enlargement, packing, and winner tests.
    radius = A(".0001")
    lo = A("1.99e-21")
    assert (17*A(".00025")).exp() < A("1.005")
    for d, minimum_area in [(".84",20),("1.36",0)]:
        k = (A(".995")*A(d)-A(".6")*A("1.005")*A(".00025")*pi.sqrt())/(3*A("1.005")*A(".411"))
        assert k*100 > minimum_area
    assert (k*(1-A(300)/16000)/2)**2 > A(".26")
    assert A(".6")*(10000*g+A("1e-55")/lo) < A(".001")
    assert 2*A(1).exp()**(-1/A(2))*f*(A("3.21")**2/16+256*g**2).exp() < 1
    assert (17*17*g).exp() < A("1.001")
    assert A("1.001")**2*4*pi*f*(64*g**2).exp()/A(".49") < A("10.4")
    assert A("10.4")/(1-10000*g*g-A("1e-55")) < 11
    assert (-16*3*4*radius).exp() > A(".98")
    assert A(".42")*4*radius < A(".00025")
    assert A("15.4")-A("4.5")*4*radius > A("15.39")
    assert 2*46*A(".921")**3/(A(".98")*A(".045")**2) < 40000
    assert A(".98")*A(".26")*A(".7")*radius**3*A("6e12") > 1
    charge = A(40000)/A("1e10")+A("6e12")*g
    assert 257*11*charge < A(".02")
    assert 257*(A(".005")+11*A(".161")) < 500*A(".98")
    assert 500*charge+A(".001") < A(".03")
    for R,gap,t in [(1,".00005","2e-5"), (5,".04",".00025")]:
        t = A(t)
        assert (A(gap)-t)*A(".26")*t**2*phi(R+t)*f > 500*g
    print("Expanded disk and contact bounds passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    lags()
    sorting()
    launch()
    step()
    contact()
