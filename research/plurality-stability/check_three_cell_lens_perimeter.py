"""Directed scalar checks for the smaller surface reserve. Run with python-flint."""
from flint import arb as A, ctx

ctx.prec = 144
pi = A.pi()
f = 1/(2*pi).sqrt()
h, p = A(".008"), A(".00002")
r = (1-h*h).sqrt()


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


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    recovery()
