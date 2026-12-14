"""Directed scalar checks for signed Gaussian interface traces, ST1–ST6."""

from flint import arb, ctx


def verify():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 144
    A, pi = arb, arb.pi()
    f = 1/(2*pi).sqrt()
    r = (1-A(".008")**2).sqrt()
    w = A("1.00102")
    assert (A(".09")**2/(2*(1+r)**2)).exp() < w
    assert 2*(-A(1)/2).exp() < A("1.214")
    assert w*A("1.214")/(4*f) < A(".762")
    p, q = A(".3317"), A("1.73")
    assert A(1)/3-A(".19")*A(".008").asin() > p
    assert pi*p*p/4 > A(".086") > (q/A(2).sqrt()).erfc()
    assert f < A(".4")
    # Mixed routes and direct crossings in a cut with a second tag.
    assert pi*p*A(".4")/2 < A("1.214")
    assert A("1.214")*A(".071") > A(".086")

    def C(a):
        return (A("1.216")+4*f)*a+2*a*a

    def E(a):
        return 2*a+4*f*a*a

    a, L = A(".01"), 25
    assert A(".086")-C(a)-A(".00415") > A(".0535")
    residual = E(a)**2/(2*A(".00415")*L)
    assert residual < A(".002")
    # Right endpoints. The density of the saving decreases on each side.
    n = 4000
    full = capped = A(0)
    for i in range(1, 3*n+1):
        t = A(i)/n
        deficit = ((q+t)/A(2).sqrt()).erfc()
        weight = 2*(1-t/L)**2/n
        full += deficit*weight
        capped += deficit.min(A(".0535"))*weight
    cost = A(1)/L+(w-1)*2*L/3
    assert full-cost > A(".0089")
    assert capped > A(".0603")
    assert capped-cost-residual > A(".001")
    assert A("1.214")*w < A("1.216")
    assert (A("1.216")+4*f+2*A(".054")+(2+4*f*A(".054"))/L
            < A("3.01"))
    assert A("3.01")*A(".054")**2 < A(".0089")
    # Outer walk. KC7 and the two proven endpoint lower bounds.
    e = A(1).exp()
    c = 3*f*e/(8*w)
    assert c*A("5.5") > A("2.23")
    assert 4*pi*c > 5
    for p0, threshold in [("3.21", "1"), ("4", "1.1"), ("5.5", "1.1")]:
        x = A(p0)**2/(4*pi*pi)
        assert (2*pi*x).sqrt()*(-x).exp()*(1+x*x/4+x**4/64) > A(threshold)
    assert A("3.21")**2 > A(".26")*4*pi*pi
    assert (A("5.2")+2*pi*a)**2/(4*pi) < A("2.23")
    # Nearest circular representative for 5.2 <= P <= 50.
    for left, right in [("5.2", 7), ("7", 50)]:
        P = A(left)
        assert P*(P/A(8).sqrt()).erfc()+(w-1)*right < A(".056")
    assert A(".086")-C(a) > A(".0535")
    assert capped-2*(3-A("2.6"))*((q+A("2.6"))/A(2).sqrt()).erfc() > A(".06")
    # Several disjoint continuations from a single small core.
    eps, eta = A(".00025"), A(".002")
    assert A(".086")-A("1.214")*eps > (q/A(2).sqrt()).erfc()
    assert 4*f*eps*2*L/3+eta < A(".0089")
    assert (3*A(".607")**2/A(".05")+2*A("1.214"))*eps < A(".0062")
    assert (A(".67")/A(2).sqrt()).erf() > A(".495")
    gain = sum(2*((A(".67")+A(i)/n)/A(2).sqrt()).erfc()
               *(1-A(i)/(n*L))**2/n for i in range(1, 3*n+1))
    M = 50*f.sqrt()*eps
    assert 2*M*(w*50/3).sqrt()+M*M < A(".066")
    assert gain > A(".577")
    assert cost+eta+f+A(".066")+6*w*A(".0062") < A(".577")
    assert A(".914")+2*(A(".607")+A("1.214"))*eta < A(".94")
    print("ST1–ST6 passed")
    print("Full and capped savings:", full, capped)
    print("Line plus weight cost, cutoff residual:", cost, residual)


if __name__ == "__main__":
    verify()
