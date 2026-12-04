"""Directed infinitesimal test of the absolute normal sign functional."""

from flint import arb, ctx


def kernel_derivative(r, lam, j, k):
    d = 1-r*r
    a = 1/(2*d)+j
    b = 1/(2*d)+k
    c = lam*r/d
    ap = r/(d*d)
    cp = lam*(1+r*r)/(d*d)
    q = c/(2*(a*b).sqrt())
    scale = ap*(1/a+1/b)
    qp = (cp-c*scale/2)/(2*(a*b).sqrt())
    h = 1-q*q
    angle = arb.pi()/2+q.asin()
    f = 1/h+q*angle/(h*h.sqrt())
    fp = 3*q/(h*h)+(1+2*q*q)*angle/(h*h*h.sqrt())
    return (fp*qp+f*(2*r/d-scale))/(4*a*b*d)


def derivative(r):
    total = arb(0)
    for j,k,m in [(2,0,1),(0,2,1),(1,1,-2)]:
        total += m*(kernel_derivative(r,arb(1),j,k)
                    -kernel_derivative(r,-arb(1)/2,j,k))
    return 3*total/(4*arb.pi()**2)


def main():
    ctx.prec = 100
    rate = arb(393)/500
    value = derivative(rate)
    if not value > arb(12)/1000:
        raise ValueError(f"Unverified sign at 393/500: {value}")
    print("Radial twist derivative of the quadratic deficit coefficient",value)


if __name__=="__main__":
    main()
