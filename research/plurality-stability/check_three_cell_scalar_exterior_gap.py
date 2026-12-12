"""Scalar exterior score separation and finite wall estimates. Run without -O."""

from flint import arb, ctx


ctx.prec = 128
one = arb(1)
pi = arb.pi()
root2 = arb(2).sqrt()


def cdf(x):
    return (one+(x/root2).erf())/2


def quantile(p):
    return root2*(2*p-1).erfinv()


def constants():
    r = arb(899)/1000
    k = arb(231)/1000
    h = arb(44)/100
    c = arb(".763")
    assert cdf(c-one/2)+cdf(c+one/2) > 3*one/2
    assert 2*cdf(-c) > arb(".445")
    assert r.acos()/(2*pi) < one/12
    assert (1-r)/(1+r) < k**2 and 1-r**2 < h**2
    assert 3*(3*one/2 - (-arb(".431")**2/(1+r)).exp())/(2*pi)*(1+r)/r < arb(".62")
    assert 1/(2*pi) < arb(".16")
    assert 2*arb(".16")*k/(1-k*k) + 2*one/3 < arb(".75")
    assert 2/(2*pi).sqrt()*(-k*k/2).exp()-2*(-1/(2*k*k)).exp()/(2*pi).sqrt() > arb(".62")
    assert 1-cdf(2/h) < one/1500
    assert 2*cdf(arb(-4)) < arb(".00007")
    cost = one/100+arb(".00007")*(1+arb(".62")*k)
    assert cost/2+cost**2/8 < arb(".0051")


def phi(x):
    return (-x*x/2).exp()/(2*pi).sqrt()


def finite_walls():
    H, span = one/2500, arb(".282")
    r0 = (1-H**2).sqrt()
    C = arb(".00017")
    assert 1/(1+r0) < arb(".500001")
    assert arb(".84")*arb(".500001")*H < C
    assert 3*(3*one/2 - (-arb(".431")**2/(1+r0)).exp())/(2*pi*r0) < span
    limit = arb("2.50001")
    assert 5/(2*r0) < limit
    assert one/2+span*H+phi(arb(0))/2 < arb(".701")
    assert 12*phi(arb(".84"))*arb(".299")*pi > limit
    assert arb(".005")-(1-r0)*arb(".84") > arb(".004")
    assert arb(".76")*phi(C)-2*phi(arb(10))/arb(".004") > span

    for tail, z, D in [(arb(0), arb("3.45"), arb("3.4")),
                       (cdf(C-arb("3.4")), arb("3.08"), arb(3))]:
        eps = arb(".8")*C + span*H + 2*tail
        assert eps < cdf(-z)
        b = arb(".3")
        for u in (b*r0, D):
            assert cdf(u-C)-cdf(u-z) > arb(".51")
        assert arb(".51")*2-1 > span*H
        assert 2*((eps+tail)*(1+b*b)*(b*b).exp()).sqrt() < phi(b+C)

    rho = arb(".84")
    assert (rho**2/2-(rho+arb("1.7")*H)**2/(1+r0)).exp() > arb(".999")
    def cross(d):
        return arb(".999")*(1-(-(1+r0)*d*d/4).exp())
    four = cross(arb(3))*4*(-rho*rho/2).exp()
    assert four > limit
    assert cdf(arb(".4")) < 2*one/3 < cdf(arb(".431"))
    two = cross(arb(3))*2*(-arb(".431")**2/2).exp()
    assert two > 3/(2*r0)
    d = arb("3.4")
    P = phi(C)-2*phi(d-C)
    Q = 4*phi(d)+2*phi(2*d)
    X = arb("1.022")
    assert P > 0 and P*X**2 - span*root2*X - Q > 0
    three = 3*cross(d)*(-X**2/6).exp()
    print("normalized lower bounds (balanced two, three, four)", two, three, four)
    assert three > limit


def translated_walls():
    """Cover 1/5000 <= k <= .231 by consecutive slabs."""
    def rate(k):
        return (1-k*k)/(1+k*k)
    margin, width, count = arb(1), arb(0), 0
    # Rational subdivision, including both endpoints of each slab.
    j = 20
    while j < 23100:
        n = min(23100, j + max(1, j//100))
        lo, hi = arb(j)/100000, arb(n)/100000
        r, upper = rate(hi), rate(lo)
        h = 2*hi/(1+hi*hi)
        noise = 2*one/3-3*((-r).acos()**2-(r/2).acos()**2)/(4*pi*pi)
        span = 3*(noise-upper.acos()/pi*(-arb(".431")**2/(1+r)).exp())/2-(1-upper)/3
        cap = 3*noise-2*upper.acos()/pi-(1-upper)/3
        def length(x):
            p = 3*one/2 + span/2 - cdf(x)
            assert one/2 < p < 1
            return x+quantile(p)
        d = length(3*lo/2).max(length(5*hi))
        width = width.max(h*d)
        assert h*d < 1
        u = upper*d
        # A symmetric interval of half-width c has mass 1/2 at ±u/2.
        a, c = arb(0), arb(6)
        for _ in range(24):
            mid = (a+c)/2
            val = cdf(mid-u/2)+cdf(mid+u/2)
            if val > 3*one/2:
                c = mid
            else:
                a = mid
        assert cdf(c-u/2)+cdf(c+u/2) > 3*one/2
        paid = 2*cdf(-c)*(2*cdf((7*one/2-h*d)/2)-1)
        margin = margin.min(paid-cap)
        count += 1
        j = n
    print("translated slabs", count, "max spacing bound", width, "min margin", margin)
    assert count == 684 and width < arb('.737') and margin > arb('.0027')


def verify():
    constants()
    margin, count = arb(1), 0
    for j in range(899,1000,2):
        r, upper = arb(j)/1000, arb(min(1000,j+2))/1000
        k = ((1-r)/(1+r)).sqrt()
        noise = 2*one/3-3*((-r).acos()**2-(r/2).acos()**2)/(4*pi*pi)
        cap = 3*noise-2*upper.acos()/pi-(1-upper)/3
        assert cap < arb(".314")
        assert 2*noise-upper.acos()/pi-(1-upper)/6 < arb(".266")
        floor = 2*one/3-noise/2+(1-upper)/3
        assert floor > arb(".59")
        for i in range(590,750,2):
            lo = arb(i)/1000
            hi = arb(i+2)/1000
            if hi < floor:
                continue
            t = lo - one/250
            c = quantile(3*one/2-t)
            a = (quantile(t)/k).min(2)
            assert t-c/5-2*k/5 > 0
            p = (t-c/5)*(2*cdf(a)-1) - 4*k*(1-(-a*a/2).exp())/25
            assert 0 < p < 1
            def deficit(m):
                return ((3*lo-3*one/2)*m - 2*hi + 4*one/3 +
                        3*(1-upper)*m*(1-m)/2 - arb(".0051")-noise)
            margin = margin.min(deficit(p)).min(deficit(one))
            count += 1
    print("retained rectangles", count, "minimum gap", margin)
    assert count == 3535 and margin > arb(".0048")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    verify()
    finite_walls()
    translated_walls()
