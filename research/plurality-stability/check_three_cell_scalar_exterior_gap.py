"""Scalar exterior score separation on [.899,1). Run without -O."""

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
    assert (1-r)/(1+r) < k**2 and 1-r**2 < h**2
    assert 3*(3*one/2 - (-arb(".431")**2/(1+r)).exp())/(2*pi)*(1+r)/r < arb(".62")
    assert 1/(2*pi) < arb(".16")
    assert 2*arb(".16")*k/(1-k*k) + 2*one/3 < arb(".75")
    assert 2/(2*pi).sqrt()*(-k*k/2).exp()-2*(-1/(2*k*k)).exp()/(2*pi).sqrt() > arb(".62")
    assert 1-cdf(2/h) < one/1500
    assert 2*cdf(arb(-4)) < arb(".00007")
    cost = one/100+arb(".00007")*(1+arb(".62")*k)
    assert cost/2+cost**2/8 < arb(".0051")
    limiting_span = (2*pi).sqrt()*3*(3*one/2-(-arb(".431")**2/2).exp())/(2*pi)
    assert limiting_span < arb(".705")
    assert 2*limiting_span**2 < 1
    assert 3*(-one/8).exp() > 5*one/2
    assert cdf(arb(".431")) > 2*one/3
    assert 2*(-arb(".431")**2/2).exp() > 3*one/2


def verify():
    constants()
    margin, count = arb(1), 0
    for j in range(899,1000,2):
        r, upper = arb(j)/1000, arb(min(1000,j+2))/1000
        k = ((1-r)/(1+r)).sqrt()
        noise = 2*one/3-3*((-r).acos()**2-(r/2).acos()**2)/(4*pi*pi)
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
