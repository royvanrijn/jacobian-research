"""Directed scalar checks for the radial trace and binary recut proof. Use python-flint."""
from flint import arb as A, ctx

ctx.prec = 200
pi = A.pi()
f = 1/(2*pi).sqrt()
g, a, b = map(A, ("2e-15", "6.5e7", "1.8e8"))
cap, q, shrink = map(A, (".0018", "2.05", ".56"))
base = A(15500)
end = shrink*base
N = A(14000)


def phi(x):
    return f * (-A(x)**2/2).exp()


def density():
    for radius, power, lo, hi, size, area in [
        (".0004", 17, ".993", "1.007", 16000, ".26"),
        (".002", 17, ".966", "1.035", 3000, ".20"),
        (".002", 17, ".966", "1.035", 16000, ".25"),
        (".01", 6, ".94", "1.062", 16000, ".20")
    ]:
        b0, l, u = map(A, (radius, lo, hi))
        assert (-power*b0).exp() > l and (power*b0).exp() < u
        for d in (".84", "1.36"):
            k = (l*A(d)-A(".6")*u*b0*pi.sqrt())/(3*u*A(".411"))
            assert k*100 > 20
        assert (k*(1-A(300)/size)/2)**2 > A(area)
    k = (A(".993")*A(".84")-A(".6")*A("1.007")*A(".0004")*pi.sqrt())/(3*A("1.007")*A("1.35"))
    assert (k*(1-A(4)/130)/2)**2 > A(".008")
    cross = (A(".966")*A("1.36")-A(".6")*A("1.035")*A(".002")*pi.sqrt())*A(".20").sqrt()/3
    assert cross > A(".19")
    assert 2*pi*2*A("1.035")*A(-9).exp()/3 < A(".001")
    assert (A(".19")-A(".001"))/A("1.035") > A(".17")
    print("Radial flux and disk density checked")


def trace():
    R = 15*b+1000
    assert R*g < A(".0004")
    assert (A("15.51")*g*R*(1+A(20)/2900)).exp()-1 < 16*g*R
    assert (A("15.51")*g*4*b).exp() < A("1.01")
    assert 4*pi*R**2*A(130-512).exp() < A("1e-100")
    assert 4*pi*R**2*A(-200).exp() < A("1e-40")
    assert 8*pi*(2*b)**2*(A(-200).exp()+A(130-512).exp()) < A("1e-50")
    assert (2*f*4*pi/3*(1+16*g*R)+A("1.6")*pi*g*R)/(1-16*g*R) < A("3.352")
    assert A("3.352")/(2*f)*(1+A(40)/2900) < A("4.27")
    # Use 4.27 in the dyadic bound and 4.21 at macroscopic search radii.
    assert A("3.352")/(2*f)*(1+40/a) < A("4.21")
    assert A("2.4")*A("3.352") < A("8.05")
    assert 3000*2**20 >= 15*b
    loss = 9000+20*4*(6*A("8.05")+36*A("8.54"))/A(".17")
    assert loss < A(".001")*b
    for confidence, bound in [(".01",350),(".38",13)]:
        assert A("1.001")*(f*(1/A(confidence)+1)*A("8.05")+A("4.21")/4)*(1+100/a)<bound
    T = A(500000)
    assert A("4.21")*15-15+A(".001") < A("4.9")*(10-350*15/T)
    assert (2*f*80+2*T+1)/(2*f*b)+120*g*R/(2*f) < A(".008")
    assert A("3.658")-A("2.999")/5 < A("3.92")*(1-(b+200)/(5*b)-350/T)
    assert A("3.008")*(1+140/b)+A(".92")*350*15/T+A(".001") < A("3.02")
    assert A(".24")-A(".02") > A(".18")
    free = 1-a/b-A(".021")/A(".18")-A(".0005")/A(".01")
    assert free*30 > 13
    k = 3-(A(".001")*b+120+60+61/(2*f))/a-120*g*b/(2*f)
    assert 6*(3-k) < A(".14")**2
    assert (1+A(".14"))**2 < A("1.30")
    assert (1-A(".14"))**2 > A(".72")
    assert 4*A(".14")/(1-2*A(".14")) < A(".78")
    assert 1-A(".78")**2 > A(".60")**2
    assert (1+20/a)/A(".60") < 2
    assert 30+3*2/A(4) < 32
    for H in (a,b):
        assert (A(".99")-42*8800*g*2*H)*cap**2 > (
            42*A("20.2")*g*2**A("1.5")*H*cap+130/H)
    print("Total variation shortfall below", loss, "free fraction above", free)


def binary():
    M = 2*phi(1)*(A(2).sqrt().erf()/2-2*phi(2))
    assert M > A(".178")
    assert 2*phi(1)**2/M < A(".66")
    assert 2*phi(1)*f/M < A("1.1")
    assert 2*phi(1)*phi(2) > 1/A(40)
    assert (A("1.415")/M).sqrt()+27*cap+A(44000).sqrt()/end+44000*cap/end < A("3.2")
    assert A("3.2")/A(".635") < A("5.1")
    assert A("10.2")*f < A("4.2")
    assert 1/phi(1) < A("4.14")
    assert 3*A(2).sqrt()*A(".25").exp() < A("5.5")
    assert 2*A(".04")**2 < A("5.5")*2*phi(1)*A(".5")**2
    assert 6*A("4.5").sqrt().erf() > A("5.5")
    assert A(".63")*shrink-A(".075")-24*cap > A(".0585")
    assert A(".635")-23/end > A(".63")
    print("Binary sections checked")


def descent():
    assert 2*((2+1/end)**3/(3*A(".0265"))).sqrt()+A(640000).sqrt()/end < A("20.2")
    assert 2*(2+1/end)*2000+480 < 8800
    t, radius = A("2e-6"), A(".016")
    err = (4*q/A(".0265")).sqrt()*cap+2000*cap**2+(146*t/end).sqrt()+1700*t
    assert err+radius < A(".0585")
    for H, E, alpha, r in [(A(187500), cap, ".20", 3000), (end, N*g*187500, ".008", 130)]:
        assert 16*H >= 1000*r
        assert 2*radius*(1/t/H+240)*E**2+(160000*2*radius).sqrt()*E/H < A(alpha)*radius**2
    assert 20/base < A(".002")
    assert A(".912")+A(".068")+A(".002") < A(".984")
    assert A(".910")**2-A(".86")**2 > A(".29")**2
    assert A(".99")-42*8800*A("1.01")*b*g > A(".83")
    assert 42*A("20.2")*A("1.01")**A("1.5")/A(".83")+A("1e-24")/(g*base**A("1.5")) < 1050
    D = A(".14")
    k = (A("4.04")*3/(4*A(".83"))).sqrt()
    assert k*((6/D).sqrt()+(A("4.14")/D).sqrt()+A("4.2")) < 32
    assert k*76005/D < 1050000
    assert cap < N*g*a
    assert 2250/a.sqrt() < A(".28")
    assert 32/base.sqrt()+1050000*N*g*base.sqrt() < A(".28")
    assert (32+1050000*cap)/(cap/(N*g)).sqrt() < A(".28")
    assert 1050*g*b+A(".28")*cap < cap*shrink.sqrt()
    assert 1050+A(".28")*N < N*shrink**A("1.5")
    assert N*g*base**A("1.5") < A(".000057")
    assert A(".96")*a > A("6e7")
    assert 1000*g < A("1e-11")
    cutoff = 5-A("1e-11")
    tail = (-cutoff**2/2).exp()
    assert tail+A("1e-9") < A(".00001")
    assert 2*(cutoff+1/cutoff)*tail+A("1e-9") < A(".0001")
    print("Terminal root energy below",N*g*base**A("1.5"))


def contact():
    low = A("1.99e-17")
    assert A(".6")*(10000*g+A("1e-55")/low) < A(".001")
    assert 2*A("-.5").exp()*f*(A("3.21")**2/16+256*g**2).exp() < 1
    assert 3*f*(16*16*g).exp()/(1-10000*g*g-A("1e-55")) < A("1.21")
    r = A(".002")
    assert (-16*3*r).exp() > A(".90")
    assert A(".42")*r < A(".002")
    assert A("15.4")-A("4.5")*r > A("15.39")
    assert A(".25")*A(".42")**2 > A(".044")
    assert 2*46*A(".921")**3/(A(".90")*A(".044")**2) < 42000
    assert A(".90")*A(".25")*A(".7")*(r/4)**3*A("5.1e10") > 1
    debit = A(42000)/A("6e7")+A("5.1e10")*g
    assert 257*A("1.21")*debit < A(".25")
    assert 257*(A(".005")+A("1.21")*A(".161")) < 70*A(".75")
    assert 70*debit+A(".001") < A(".06")
    Y = 70*g
    assert phi(1)*f > A(".06")
    assert A("1.5")*f+Y < A(".6")
    assert (A(".04")-A(".01"))*A(".20")*A(".01")**2*phi("5.01")*f > Y
    assert 2*A(".04")/A(3).sqrt() < A(".05")
    t, length, gap = map(A, (".00004", ".4", ".00006"))
    flux = ((2*A(".6")*Y).sqrt()+Y/((gap-t)*length))/(phi(A(".05")+t+length)*f)
    assert flux < A(".26")*t/2
    assert 2*gap/A(3).sqrt() < A(".00007")
    print("Contact feedback below",257*A("1.21")*debit,"strip cost",flux)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    density()
    trace()
    binary()
    descent()
    contact()
