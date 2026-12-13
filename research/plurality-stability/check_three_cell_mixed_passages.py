"""Directed scalar checks for the closed boundary test."""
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


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    boundary()
