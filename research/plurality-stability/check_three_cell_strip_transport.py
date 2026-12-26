"""Directed margins for STR1–STR4. Requires python-flint and assertions."""
from flint import arb as A, ctx

ctx.prec = 200
pi = A.pi()
f = 1/(2*pi).sqrt()
g, a, b = map(A, ("2e-17", "2.25e9", "2.1e10"))
cap, q, shrink = map(A, (".0018", "2.05", ".56"))
base = A(350000)
end = shrink*base


def phi(x):
    return f * (-A(x)**2/2).exp()


def transport():
    # Clipping, conditional path debit, tilt and packing as in IL3.
    low = A("3.99e-19")
    assert A(".6")*(10000*g+A("1e-55")/low) < A(".001")
    assert 2*A("-.5").exp()*f*(A("3.21")**2/16+256*g**2).exp() < 1
    assert (17*17*g).exp() < A("1.001")
    assert A("1.001")**2*4*pi*f*(64*g**2).exp()/A(".49") < A("10.4")
    assert A("10.4")/(1-10000*g*g-A("1e-55")) < 11
    r = A(".0008")
    assert (-16*3*r).exp() > A(".96")
    assert A(".42")*r < A(".0004")
    assert A("15.4")-A("4.5")*r > A("15.39")
    assert A(".26")*A(".42")**2 > A(".045")
    assert 2*46*A(".921")**3/(A(".96")*A(".045")**2) < 40000
    assert A(".96")*A(".26")*A(".7")*(r/4)**3*A("8e11") > 1
    debit = A(40000)/A("2e9")+A("8e11")*g
    assert 257*11*debit < A(".11")
    assert 257*(A(".005")+11*A(".161")) < 550*A(".89")
    assert 550*debit+A(".001") < A(".03")
    Y = 550*g
    assert A("1.5")*f+Y < A(".6")
    assert (A(".04")-A(".002"))*A(".2")*A(".002")**2*phi("5.002")*f > Y
    t, length, gap = map(A, (".00004", ".4", ".00006"))
    flux = ((2*A(".6")*Y).sqrt()+Y/((gap-t)*length))/(phi(1+t+length)*f)
    assert flux < A(".26")*t/2
    assert flux < A("1.95e-6")
    assert (gap-t)*A(".26")*t**2*phi(1+t)*f < Y
    assert 2*gap/A(3).sqrt() < A(".00007")
    print("Projected length cost", flux, "below", A(".26")*t/2)


def winner_disks():
    for radius, lo, hi, size, area in [
        (".0004", ".993", "1.007", 16000, ".26"),
        (".002", ".966", "1.035", 3000, ".20")
    ]:
        b0, l, u = map(A, (radius, lo, hi))
        assert (-17*b0).exp() > l and (17*b0).exp() < u
        for d in (".84", "1.36"):
            k = (l*A(d)-A(".6")*u*b0*pi.sqrt())/(3*u*A(".411"))
            assert k*100 > 20
        assert (k*(1-A(300)/size)/2)**2 > A(area)
    print("Winner area bounds passed")


def sorting():
    # A distant inversion of cell occupancies spends the directed sum.
    assert 1-2*A(".12") > 5*A(".15")
    assert 2*(1+A(".5")*5*A(".15")/A(".12")) < 10
    lag, m, v = map(A, (".32", "1.05", ".80"))
    d, u = v/A(3).sqrt()-lag, m-v
    assert 2*A(2).sqrt()*(m*m).exp()/(A(".15")*phi(lag)) < 2*lag*240
    assert 2 < 2*lag*240*6*phi(lag)*phi(v)*d*d
    assert 2 < 2*lag*240*2*phi(lag)*phi((v*v+u*u).sqrt())*u*u
    assert 2*((2+1/end)**3/(3*A(".0265"))).sqrt()+A(640000).sqrt()/end < A("20.2")
    assert 2*(2+1/end)*2000+480 < 8800
    M = 2*phi(1)*(A(2).sqrt().erf()/2-2*phi(2))
    assert (2+2/a)**3/(3*M) < A("15.1")
    assert (2+2/a)*phi(1)/(M*phi(2)) < 54
    print("Large-error fibers and area bounds passed")


def launch():
    top, budget = 204*b, A("5e7")
    R = top+1000
    assert (A("15.51")*g*R*(1+20/a)).exp()-1 < 16*g*R
    assert (A("15.51")*g*4*b).exp() < A("1.01")
    assert A("15.51")*A("1.01") < 16
    assert 32*(pi/2).sqrt()+A("1.6") < 42
    assert 2*b*g < A(".0004")
    assert 4*pi*R**2*A(130-512).exp() < A("1e-100")
    assert 4*pi*R**2*A(-200).exp() < A("1e-40")
    assert 8*pi*(2*b)**2*(A(-200).exp()+A(130-512).exp()) < A("1e-50")
    assert (2*f*4*pi/3*(1+16*g*R)+A("1.6")*pi*g*R)/(1-16*g*R) < A("3.352")
    assert A("3.352")/(2*f)*(1+40/a) < A("4.21")
    for gamma,K in [(".01",350),(".035",98)]:
        assert A("1.001")*(f*(1/A(gamma)+1)*A("8.05")+A("4.21")/4)*(1+100/a)<K
    assert A("4.21")*12/11 + A(350)*12/11/budget*5 < A("4.9")
    assert (2*f*80+2*budget+1)/(2*f*b)+120*g*R/(2*f) < A(".020")
    assert A("3.67") < A("3.92")*(1-(b+200)/(17*b)-350/budget)
    assert A("3.02")*(1+140/b)+A("3.92")*350*R/budget/b < A("3.03")
    assert A("3.03")/A("3.72")+A(98)/1350 < 1-a/b
    loss = 120*g*b+5900/a
    assert (A("15.1")*loss).sqrt()+54*loss < A(".26")*A(".35")**2
    assert 2*A(".35")**2 < A(".9")**2
    for H in (a,b):
        assert (A(".99")-42*8800*g*2*H)*cap**2 > (
            42*A("20.2")*g*2**A("1.5")*H*cap+5800/H)
    print("First comparison passed")


def descent():
    l, u, v, box = map(A, (".635", ".86", ".912", "1.01"))
    sector, offset, shift = map(A, (".0585", ".068", ".075"))
    t, radius = A("2e-6"), A(".016")
    err = (4*q/A(".0265")).sqrt()*cap+2000*cap**2+(146*t/end).sqrt()+1700*t
    assert err+radius < sector
    assert radius*end >= 3000
    assert 2*radius*(1/t/end+240)*cap**2+(160000*2*radius).sqrt()*cap/end < A(".20")*radius**2
    assert 2*sector/A(3).sqrt() < offset
    assert 2*offset < A(".96")*shrink
    assert ((1+q)/A(".0265")).sqrt()+2000*cap+A(146000).sqrt()/end+1700000*cap/end < 15
    assert 15/l < 24
    assert 2*(15+u*24)*cap/A(3).sqrt() < shift
    assert box/shrink < q and v+shift < box
    assert l-offset > shrink and v+offset+A(".0002") < 1-radius
    assert 20/end < A(".0002")
    assert (v-A(".001"))**2-u**2 > A(".29")**2
    assert shift+24*cap < A(".29") and l-A(".0002") > sector
    den = A(".99")-42*8800*box*b*g
    assert den > A(".83")
    den = A(".83")
    assert 42*A("20.2")*box**A("1.5")/den+A("1e-24")/(g*base**A("1.5")) < 1050
    for E, D, cost in [(cap, ".14", 2250), (A(".0000231"), ".22", 190)]:
        D=A(D)
        assert u-l-81*300*E**2-A(".001") > D
        debit = (208/D).sqrt()+82100*E/D+(271/D).sqrt()+20
        assert (A("4.04")*3/(4*den)).sqrt()*debit < cost
    assert 48*f < 20
    assert cap <= 40100*g*a
    assert 11500*g*A("1e8") <= A(".0000231")
    assert (1050*g*b+2250*cap/A("1e8").sqrt())/shrink.sqrt() < cap
    for K, radius, N in [(2250,a,40100),(2250,A("1e8"),11500),(190,base,11500)]:
        assert 1050+K*N/radius.sqrt() < 11500*shrink**A("1.5")
    assert 11500*g*base**A("1.5") < A(".000048")
    assert A(".96")*a > A("2e9")
    assert 1000*g < A("1e-12")
    cutoff = 5-A("1e-12")
    tail = (-cutoff**2/2).exp()
    assert tail+A("1e-11") < A(".00001")
    assert 2*(cutoff+1/cutoff)*tail+A("1e-11") < A(".0001")
    print("Descent passed, terminal root energy below",11500*g*base**A("1.5"))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    transport()
    winner_disks()
    sorting()
    launch()
    descent()
