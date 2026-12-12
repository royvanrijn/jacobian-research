"""Directed scalar checks for the arclength tests JA1--JA10."""

from flint import arb, ctx


def verify():
    if not __debug__:
        raise RuntimeError("Run without -O")
    ctx.prec = 144
    a = arb
    one = a(1)
    pi = a.pi()
    root = a(2).sqrt()
    p0 = one/(2*pi).sqrt()
    p1 = p0*(-one/2).exp()
    eps = a(".001")

    def tail(x):
        return (one-(x/root).erf())/2

    def reserve(q, r, length, end=3):
        # Decreasing positive integrand, 1024 right rectangles per unit.
        k = (1-r)/r
        total = a(0)
        for j in range(1, end*1024+1):
            t = a(j)/1024
            total += tail(q+t)*(-k*t*t).exp()*(1-t/length)**2
        return 4*r.sqrt()*total/1024

    lo, cut = a(".899"), a(".985")
    L = a(25)
    assert tail(a(".431")) < one/3
    assert (a("1.5")-(-a(".431")**2/(1+lo)).exp())/pi < a(".19")
    assert 2*(1-lo*lo).sqrt()/9 < a(".19")
    assert 1-2*tail(a(".74")) > a(".54")
    assert 4*p1/(2*p0) < a("1.214")
    for r, mass, q, cap, target in [
            (lo, a(".269"), a("1.91"), a(".026"), a(".038")),
            (cut, a(".303"), a("1.8"), a(".0095"), a(".053"))]:
        assert one/3-a(".19")*r.acos()+2*(1-r)/9 > mass
        assert 1-pi*mass**2/4 < 1-2*tail(q) < a(".944")
        # Upper bound on the integrated cost of the shift by 1/10.
        beta = (1-r)/(2*(1+r))
        B = a(".01")*(1+2*beta)
        shift = (2*pi*(1-r)).sqrt()/(2*(1+r)*(1+r).sqrt())
        shift *= (B*beta).exp()*(B+a(".4")*p0)
        assert shift < cap
        if r < a('.9'):
            d = (1-cut*cut)/(2*cut)
            end_cost = (-d*L*L).exp()/(d*L)
            assert end_cost < a(".0003")
        else:
            end_cost = 1/L
        same = reserve(q, r, L)
        pair = reserve(a(".74"), r, L)
        assert same > target > cap+end_cost+eps
        assert pair > a(".46") > cap+end_cost+eps+p0
        print("r >=", r, "same tag lower", same.lower(), "two tags lower", pair.lower())
        print("       upper costs before switch", (shift+end_cost+eps).upper())

    assert 14*tail(a("3.5")) < a(".0033")
    assert a(".038") > a(".026")+eps+a(".0033")
    assert a("3.21")**2/(4*pi*pi) > a(".26")
    b = (1/lo-lo).sqrt()
    assert b < a(".463")
    assert a(".2")*a("3.5")*b/2+a(".01")+(a("3.5")*b)**2/3 < a("1.22")
    assert ((1-lo)/(2*(1+lo))*(a(".1")+a("3.5")*b)**2).exp() < a("1.09")
    assert a("1.09")*a("1.22") < 2
    assert reserve(a("1.91"), lo, L, end=1) > a(".03") > 2*eps*a("7.001")*p0

    # Short returning arcs and a compact graph inside a tiny disk.
    K = 4*pi*p1
    assert K*(a("3.211")**2/16).exp() < a("5.80") < 2*pi-a(".13")
    assert K*(a(".501")**2/16).exp() < a("3.09")
    assert 40*a("1.545").cos() > 1
    assert 2*p0 < a(".8")
    assert a(9).log()/a(".8") > a(".005").exp()/p0
    assert 2*(a(".13")/2).sin() > a(".001214")/a(".01")
    assert 3*(-a(".1")**2/2).exp() > 4/one.exp()
    assert 1+3*a(".001214") < a("1.08")
    assert 944+2*68 == 1080
    print("JA scalar checks passed")


if __name__ == "__main__":
    verify()
