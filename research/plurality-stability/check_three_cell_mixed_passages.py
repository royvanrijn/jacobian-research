"""Directed scalar checks for the closed boundary and mixed passage tests."""
from flint import arb as A, ctx

ctx.prec = 160
pi = A.pi()
f = 1/(2*pi).sqrt()
h = A(".008")
r = (1-h*h).sqrt()


def boundary():
    assert (h*h*22**2/(2*(1+r)**2)).exp() < A("1.004")
    assert r.sqrt()*A("2.9") > A("2.899")
    assert (-A(1)).exp()/f < A(".923")
    # Left endpoints for increasing terms and right endpoints for losses.
    n = 1000
    for i in range(2899, 6100):
        lo, hi = A(i)/n, A(i+1)/n
        x, y = (lo/(2*pi))**2, (hi/(2*pi))**2
        term = total = A(1)
        for j in range(1, 6):
            term = term*(x/(2*j))**2
            total = total+term
        circle = f*lo*(-y).exp()*total
        u = lo/2
        line = (u/A(2).sqrt()).erf()-2*f*(1-(-u*u/2).exp())/u
        ceiling = A("1.004")*(A(".5")+A(".923")*hi/(4*pi))
        assert (circle+line)/2-ceiling > A(".001"), (i, (circle+line)/2-ceiling)
        if 3000 <= i < 5000:
            assert 3*circle/4-ceiling > A(".0002"), i
    print("Closed boundary [3,5], two arcs [2.899,6.1] in b units passed")


def payments():
    assert h.asin()*f/h < A(".4")
    assert 21*h < A(".17")
    assert 4*A(4).log() < A("5.55")
    assert 4*(2/A(".48")).log() < A("5.72")
    for n, gain, length in [(1, "2.68", "2.5"), (2, "1.30", "5"), (3, ".84", "7")]:
        g, u = A(gain), A(length)
        assert 2*A(".96").log()+2*A(4).log()/n > g
        assert A("5.72") < 2*(g+A("5.55"))
        assert budget(g, u) > A(".01")
        print(n, "tags, lower bound at", length, budget(g, u))
    g = A("2.68")
    x = A(".8")
    assert A("5.55")*x < A("4.441")
    assert budget(g, 6-x) > A("4.59")
    assert budget(g, x)+budget(g, 6-x) > A(".15")
    assert 2*budget(g, A(3)) > A(".15")
    print("Unequal constant-tag routes of total length at least 6h passed")


def budget(g, u):
    c = A(".17")
    e = (-c*u).exp()
    return (g*u-(g+A("5.55"))*A(".8")).min(
        g*(1-e)/c-(g+A("5.55"))*A(".4")*(1+e))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    boundary()
    payments()
