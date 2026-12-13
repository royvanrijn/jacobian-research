"""Directed checks for SJ1 through SJ4. No numerical compactness scale."""

from flint import arb, ctx


def verify():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 144
    a = arb
    pi = a.pi()
    root = a(2).sqrt()
    f = 1/(2*pi).sqrt()
    p1 = f*(-a(1)/2).exp()
    h, r = a(".008"), a(".9999")
    assert 1-h*h > r*r

    def tail(x):
        return (1-(x/root).erf())/2

    # SJ1. The finite-width compactness argument has room for a b collar.
    def exponent(radius):
        return radius**2/(2*(1+r)**2)

    assert a(".09")+h*h/r < a(".10")
    assert exponent(a(".10")+2*h) < a(".002") < 1-a(2).log()
    assert 4*p1 < a(".968")
    drift = (-a(".10")**2/8).exp()
    assert drift*(pi-a(".01"))/(4*pi) > a(".242")
    assert 4*drift*f*(1-f) > 2*f
    assert 4*drift*(-a(".5")).exp()/(2*pi) > 4/(a(1).exp()*4*pi)

    # SJ2. Truncated angular integral and incidence multiplicity.
    t = a(".47")
    assert a(".33013") < a(1)/3-a(".4")*h
    assert a(".33013")-a(".572")*t-a(".27")*t*t > 0
    mass = (a(".33013")*t*t/2-a(".572")*t**3/3-a(".27")*t**4/4)
    mass *= (-a(".09")*t-h*h*t*t/2).exp()
    assert mass > a(".0128") and a(".0601")/r**2 < a("4.7")*mass

    # SJ3. JA6 on pairs, circles and small returns.
    eps, loss = a(".001"), a(".00106")
    assert exponent(a(".09")+25*h*h/r).exp() < 1+loss
    assert 1-pi*(a(1)/3-a(".2")*h)**2/4 < a(".914")
    cost = a(1)/25+loss*50/3+eps
    for q, x, bound, penalty in [
            ("1.73", ".914", ".065", a(0)), (".74", ".54", ".51", f)]:
        assert 1-2*tail(a(q)) > a(x)
        total = a(0)
        for j in range(1, 3001):
            s = a(j)/1000
            total += tail(a(q)+s)*(1-s/25)**2
        assert 4*r*total/1000 > a(bound) > cost+penalty
    assert 14*tail(a("3.5")) < a(".0033")
    assert 50*loss+a(".0033")+eps < a(".065")
    assert 4*r*sum(tail(a("1.73")+a(j)/1000)*(1-a(j)/25000)**2
                   for j in range(1, 1001))/1000 > 7*loss+2*eps*8*f
    assert (a(9).log()/a(".8") >
            (1+loss)*a(".005").exp()/f)
    assert 2*p1/f < a("1.214")
    assert 2*a(".065").sin() > a(".001214")/a(".01")
    assert 4*pi*p1*(loss+a("3.211")**2/16).exp() < a("5.81") < 2*pi-a(".13")
    assert (a("5.81")+a(".13"))/2 < 3 and a("1.5").cos()/2 > eps
    assert 4*pi*p1*(loss+a(".501")**2/16).exp() < a("3.094")
    assert a("1.547").cos() > a(1)/44
    assert 3*(-a(".005")).exp() > 4*(1+loss)/a(1).exp()
    assert a(".914")+3*a(".001214") < a("1.08")

    # SJ4. Reciprocal slope and curvature savings on paired paths.
    assert tail(a(".44")) < a(1)/3
    assert (a(".44")**2/2).exp() < a("1.11")
    assert 4*f*f*a("1.11") < 1
    assert a(".914")+4*a("1.214")*eps < a(".92")
    assert (4/(a("1.11")*a(".92"))-2*a("1.01"))/2 > a(".94")
    assert 4/(a("1.11")*a(".995214"))-2 > a("1.6")
    print("SJ1–SJ4 scalar comparisons passed. No effective c, N or delta.")


if __name__ == "__main__":
    verify()
