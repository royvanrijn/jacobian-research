"""Directed scalar checks for the short lens comparison. Run with python-flint."""
from flint import arb as A, ctx

ctx.prec = 144
pi = A.pi()
f = 1/(2*pi).sqrt()
h, p = A(".008"), A(".00002")
r = (1-h*h).sqrt()
c = A(".17")


def phi(x):
    return f*(-A(x)**2/2).exp()


def tail(x):
    return (A(x)/A(2).sqrt()).erfc()/2


def recovery():
    G, Q = A(".00007"), A(".0000083")
    delay = G/phi("2.37")
    assert (2*delay.sqrt()+6*G).asin() < A(".12")
    assert (6*G/A(".1")).sqrt().asin() < A(".12")
    lost = (A(".67")+4*A(".12"))/(2*pi)+1-A("-.005").exp()+phi("2.35")/f
    assert lost+(pi*A("2.35")*A(2).exp()*G+13800*Q)*f+p < 1/A(3)
    dx, dy, dc = A(".016"), A(".84"), A(".001")
    assert 900*A("1e-7") < dx and 2000000*A("1e-7") < dy
    b = A(".34")*A(".8")*A("2.51")
    assert A(".119")-b*dx > A(".108") and 1-b*dy > A(".426")
    assert A(".108")*22**2 > 1+A("2.24")*22
    assert (1+A("2.24")**2/A(".432"))/A(".426") < 30
    assert dx*22**2+dy*30+dc < 54
    assert 2*f*h/r*A(".158") < A(".0011")
    assert A("1.5")*A(".0011")/(pi*A("1.9")) < A(".0003")
    assert A(".119")-A(".34")*(A("1.18")*dx+A(".014")) > A(".107")
    assert 1-A(".34")*A("1.18")*dy > A(".66")
    assert A(".0003")+A(".34")*(A("1.18")*dc+A(".0048"))+A("1e-25") < A(".0024")
    assert (A(".0024")+A(".064")**2/(4*A(".107")))/A(".66") < A(".019")
    assert A(".107") > A(".0024")+A(".064")
    assert A("5.1")+A("2.51")*(dx+dy*A(".019")+dc)+A("2.6") < 9
    assert 3*80000*A(".019")*p**2 < A(".00001")
    print("Smaller reserve, signed widths and displacement passed")


def costs():
    assert 2*A("3.84").log() > A("2.68")
    assert 2*(2/A(".96")).log() < A("1.47")
    assert 2*(A(".96").log()+A(4).log()/3) > A(".84")
    assert 2*A(50).log() < 8
    assert A(".1")-A("5.2")*h/r-p > 7*h
    assert 21*h/(1+r) < A(".085") and (21+2*h)*h < c
    assert (-21*p-p*p/2).exp() > A(".999")
    assert A(".96")*A(".999")*f > A(".38")
    assert phi(1)*A(".085")**2 + 5*(1-r)*f < A(".0019")
    assert 1/A(3)-A(".19")*h.asin() > A(".331")
    assert A(".47")*A(".999") > A(".469")
    error = 8*9*(2*c).exp()*(2*tail(A("3.5")-A(".085"))+(-(5*r)**2/2).exp())
    assert error < A(".08")
    assert 20+A("10.5")*h < A("20.1")
    # Terminal marginal and exit at 21, using the distance to the end.
    assert (1/A("21.1")-phi(21)/(21*phi("20.1")))/h > A("5.88")
    assert A(".445")*phi(21)/phi("20.1") < A(".001")
    assert A(".84")*A("5.88")-A("3.78")*A(".446") > A("3.25")
    print("Tangent, perimeter, reuse and terminal estimates passed")


def mass(x):
    return (1-(-c*x).exp())/c


def exits(x):
    return 2*(x*tail(x)+f-phi(x))+A(".0019")*x


def trunk(z, slope):
    # Integral from 0 to 2 of exp(-(z+t)^2/2-slope*t).
    return ((z+slope)**2/2-z*z/2).exp()*(tail(z+slope)-tail(z+slope+2))/f


def grid():
    n = 200
    xs = [A(i)/n for i in range(5*n+2)]
    m = list(map(mass, xs))
    debit = [A("2.68")*m[i]-A("5.62")*exits(xs[i+1]) for i in range(5*n+1)]
    term = [A("3.25")*(-c*(xs[i+1]+A("5.5"))).exp() for i in range(5*n+1)]
    count = 0
    for k in range(5*n+1):
        # x+y <=5. Cap the upper sum only for the two-variable estimates.
        length = xs[min(5*n,k+2)]
        prob = A(".331")-length**2/(8*pi*pi)
        assert prob > 0
        z = -A(2).sqrt()*(2*prob-1).erfinv()
        side = (-z*z/2).exp()
        left, right = trunk(z,A(0)),trunk(z,c)
        both = A(".38")*(-(length/2+A(".085"))**2/2).exp()
        for i in range(k//2+1):
            j = k-i
            radial = (-c*xs[i+1]).exp()
            mutual = both*radial*xs[i]*xs[j]
            net = (debit[i]+debit[j])/2+mutual
            source = A(".469")*((m[i]+m[j])*side+left+radial*right)
            assert net+source > A(".08"), (i,j,net,source)
            assert net+(term[i]+term[j])/2 > 0, (i,j,net,term[i],term[j])
            count += 1
    print(count, "ordered length boxes passed both comparisons")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    recovery()
    costs()
    grid()
