"""Bounds for MULTIVARIATE_PRIVATE_ONE_ROOT_FLOW.md (python-flint 0.9.0)."""
from argparse import ArgumentParser

from flint import acb_poly, arb, ctx


def require(condition):
    if not condition:
        raise ArithmeticError("inconclusive enclosure or failed inequality")


def sections(m, extra):
    ctx.prec = 2 * m + 128 + extra
    coeff = [arb(1)]
    for j in range(1, m + 1):
        coeff.append(coeff[-1] * m / j)
    roots = acb_poly(coeff).roots(1e-10)
    require(len(roots) == m)
    return [(u, u / abs(u)) for u in roots]


def finite(extra):
    lower = sections(1, extra)
    count = 0
    for n in range(1, 256):
        upper = sections(n + 1, extra)
        shift = arb(1) / n**2
        for u, a in lower:
            for v, b in upper:
                require(4 * abs(a - b) > abs(u - v) + shift)
                count += 1
        lower = upper
    require(count == 255 * 256 * 257 // 3)
    print("Consecutive sections through 255,256:", count, "pairs")


def analytic(extra):
    ctx.prec = 128 + extra
    d = arb
    pi = arb.pi()
    require(d(2) * 4**4 / (24 * d(4).exp()) > 1 / d("2.6"))
    require(d(".27") * d("1.27").exp() < 1)
    require(2 * ((1 + d("1.04") / 16) / d(1).exp()).sqrt() < d("1.26"))
    a = d("1.36")
    require(2*a + d(8)/96 + d(2)/16 < pi)
    require(3*a + d(27)/96 + d(3)/16 < 3*pi/2)
    require(3 + d(27)/96 + d(3)/16 + (d("1.26")/d("1.90")).asin() < 3*pi/2)
    r = d(".915")
    require(2*16*r.sqrt()*(d(3)/32).sin() > d("2.86"))
    require(2*16*r.sqrt()*(d(2)/32).sin() > d("1.90"))
    require((a*a+9).sqrt() < d("3.30"))
    require(1-d("1.26")/d("2.86") > d(".55"))
    require(r*(d("4.5")-d(81)/(24*256)) - a*a/2 - a**3/(48*r)
            - (d("2.6")*d("3.30")/(r*d(".55"))).log() > d(".28"))
    c = d(".71")
    require(c+c*c/d("1.35")**2+c*(1-c)/(16*d("1.35")) < 1)
    for x, r in [(a, d(".84")), (d("2.5"), d(".27"))]:
        l = (d("2.6")*d("2.3")*x/(r*c)).log()
        require(d("2.3")**2 - 2 - 2*(1-r)/(3*r) > 2*l/x**2)
        require(l + d("1.6") < d("3.2")*x)
    require(-256*(1-2/(d(1).exp()*c*256)).log() < d("1.09"))
    require(1-d(".035")*d("2.35")-d(".29")*d("2.35")*d("1.001") > d(".235"))
    require(d("3.2")/d(".235")*d("1.001")*(d(257)/256).sqrt()*d(".001").exp() < d("14"))
    require(d("1.88").sin()/d("1.88") > d(".50"))
    require(d("1.88")*d("1.88") + d(".04")**2 < d("1.89")**2)
    require(d(".95")+d(".04")*d(".041").exp() < 1)
    require(d(".95")**2/2*d(".50") > d(".21")*d("1.05"))
    require(d(".95")**2/2*d(".98") > d(".41")*d("1.05"))
    print("Analytic section bounds passed")


def flow(extra):
    ctx.prec = 128 + extra
    d = arb
    b = 1 / d(48)
    U = d("1.022")

    def g(R):
        return 1 / ((1-b)*(1-(R+1)*b)) - 1

    def tail(R):
        return (R*b)**2 / (2*(1-R*b))

    dh = (1+g(3))*(b/(1-4*b) + b*b*(4/(1-4*b)+1/(1-b)))
    x = 1/(2-U*(1+g(2)))
    xu = x*(1+g(2))/(2-U*(1+g(2)))
    xh = (d(1)/9+U*dh*x)/(3-U*(1+g(3)))
    w = U*g(2)*x
    wu = g(2)*(x+U*xu)
    wh = U*(dh*x+g(3)*xh)
    l = 1-w
    require(l > d(".89"))
    q = U + (1+2*w)/l
    qu = 1 + 2*wu/l + (1+2*w)*wu/l**2
    qh = (1+3*wh)/l + (1+2*w)*wh/l**2
    rest = tail(3)*x/l
    rest_u = tail(3)*(xu/l+x*wu/l**2)
    rest_h = d("1.5")*(tail(4)*xh/l + tail(3)*x*wh/l**2
                       + (4*b**2+16*b**3)/(1-4*b)*x/l)
    v = b/(1-b) + b*q/2 + rest
    vu = b*qu/2 + rest_u
    vh = b*b/(1-b) + b*b*q/2 + b*qh/2 + rest_h
    require(v < d(".049") and vu < d(".024") and vh < d(".020"))
    require(d(".024") * (d(".049")+U*d(".024")).exp() < d(".026"))
    print("Flow bounds passed")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--extra-bits", type=int, default=0)
    args = parser.parse_args()
    require(args.extra_bits >= 0)
    analytic(args.extra_bits)
    flow(args.extra_bits)
    finite(args.extra_bits)
