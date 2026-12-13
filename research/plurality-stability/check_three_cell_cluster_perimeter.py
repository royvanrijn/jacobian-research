"""Directed scalar margins for the collective perimeter test. Use python-flint."""
from flint import arb as A, ctx

ctx.prec = 160
pi = A.pi()
f = 1/(2*pi).sqrt()
h, p = A(".008"), A(".00002")
r = (1-h*h).sqrt()
slope = A(".085")
theta = A(".459")


def tail(x):
    return (x/A(2).sqrt()).erfc()/2


def common():
    assert 1/r.sqrt() < A("1.001")
    assert (h*h*22**2/(2*(1+r)**2)).exp() < A("1.004")
    assert (21+p)*h/(r.sqrt()*(1+r)) < slope
    assert (21+p)*h/(1+r) < slope
    assert A(".1")-A("5.2")*h/r-p > 7*h
    assert 1/A(3)-A(".19")*h.asin() > A(".331")
    assert (-(42*p+p*p)/(1+r)-21**2*(1-r)/(2*(1+r))).exp() > A(".995")
    # Outgoing cross-arm tangent charges on a patch and incoming on a passage.
    assert 2*A(24).log()*A(".446") < A("3.25")
    assert A(24).log()/2 < A("1.6")
    assert (1/A(".96")).log()/2 < A(".021")
    assert 2*A(200).log() < 11
    assert 44*tail(A("3.915"))/A(".995") < A(".003")
    assert (A(".46")*r.sqrt()-theta)*(-(A(".66")+2)**2/2).exp() > (
        A("1.642")*(-(5*r)**2/2).exp()+20*tail(A("5.915")))/A(".995")
    print("Stability, weight, support, cross-arm and terminal bounds passed")


def row(lens):
    if lens:
        L, v, k, z = map(A, (".6", "1.24", ".75", ".66"))
        a, mu, C = map(A, (".95", "1.064", "4.52"))
    else:
        L, v, k, z = map(A, (".2", "1.08", ".5", ".62"))
        a, mu, C = map(A, (".983", "1.049", "3.76"))
    assert v*r > A(".5")
    loss = L/(4*pi)*f*A("2.008")*v/k*(L**2/(8*(v-1))).exp()
    assert tail(z-(0 if lens else L/2)) < A(".331")-loss
    assert (-slope*L).exp() > a
    assert 2-A(".48")*(1+(-slope*L).exp()) < mu
    coeff = A(".96")*(1+a*a+2*a*(-L**2/8).exp())
    if lens:
        coeff = A("1.92")*(1+a*a)+A(".96")*a*(-L**2/8).exp()
        assert A(".96")*(4*a+(1+a*a)/2) > C
    assert coeff > C
    B = C-2+2*mu
    first = 2*(2*B*theta).sqrt()
    assert first*(-z*z/4).exp() > 2*mu
    # Lower sums up to 1.99. The remaining negative Gaussian tail is exact.
    n = 2000
    end = A("1.99")
    assert A("1.001")*end < 2
    step = end/n
    value = A(0)
    for i in range(n):
        lo, hi = step*i, step*(i+1)
        d = first*(-hi*hi-(z+A("1.001")*hi)**2/4).exp()-2*mu*(-lo*lo/2).exp()
        value += d*(-slope*hi).exp() if d > 0 else d*(slope*hi).exp()
    value = f*step*value-2*mu*(slope**2/2).exp()*tail(end-slope)
    margin = 2*value+theta*a*a*(-z*z/2).exp()
    assert value < 0 and margin > A(".02"), margin
    print("L =", L, "removed probability <=", loss, "net lower margin", margin)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    common()
    row(False)
    row(True)
