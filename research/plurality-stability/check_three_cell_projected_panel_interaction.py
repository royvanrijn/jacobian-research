"""Directed scalar checks for the positive Gaussian panel projection."""

from math import factorial

from flint import arb, ctx


def relative_error(upper_rate, order, radius):
    b = arb(upper_rate) / 100
    h = arb(radius) / 1000
    lam = ((1 - b*b) / b).sqrt()
    s = h / lam
    convolution = 24 * (arb(1)/25).exp() / (arb.pi().sqrt()*lam) + 10
    k = 2*order
    total = arb(0)
    for pairs in range(order+1):
        power = k - 2*pairs
        count = factorial(k)//(2**pairs*factorial(pairs)*factorial(power))
        peak = (5*arb(power)*(-arb(1)).exp()/2)**(power//2) if power else arb(1)
        total += count*peak
    return (2*(6*s*s).exp()*total*s**k*convolution
            / ((arb(9)/10)*factorial(order)**2))


def main():
    ctx.prec = 128
    b = arb(19)/20
    assert b/(1-b*b).sqrt() < arb(10)/3
    assert (-arb(1250)/19).exp() < arb("1e-28")
    assert (arb(10)/3)*(-arb(625)/19).exp() < arb("2e-14")
    sigma2 = 1-b*b
    depth = arb(1)/5000
    price_factor = 4*(2/arb.pi()).sqrt()*b/sigma2.sqrt()
    price_factor += ((arb(49)/100+depth**2)/2).exp()/sigma2
    assert price_factor < 23
    for rate, order, radius in [
        (91, 4, 80), (91, 6, 130), (91, 8, 170),
        (95, 4, 57), (95, 6, 95), (95, 8, 125),
    ]:
        error = relative_error(rate, order, radius)
        assert error < arb(4)/1000
        print("upper rate", arb(rate)/100, "Taylor degree", order-1,
              "panel radius", arb(radius)/1000, "relative error", error)


if __name__ == "__main__":
    main()
