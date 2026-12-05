'''Directed constants for matched angular quota swaps.'''

from flint import arb, ctx


def pair_integral(coefficient):
    variance = 1 - coefficient**2
    return (1/variance
            + coefficient*(arb.pi()/2 + coefficient.asin())
              / (variance * variance.sqrt()))


def shell_constant(rate, rays, cutoff):
    variance = 1 - rate**2
    angle = 2*arb.pi()/rays
    width = cutoff/arb(3).sqrt()
    assert 2*width < angle
    total = pair_integral(rate)
    for k in range(1, rays):
        separation = min(k, rays-k)*angle - 2*width
        total += pair_integral(rate*separation.cos())
    return 2*rays*variance*total/(3*arb.pi()**2)


def main():
    ctx.prec = 120
    rate = arb(181)/200
    floor = arb(41)/150
    derivative = 2*(1-floor).log()**2+floor**2/2
    for rays, cutoff, bound, margin in (
        (3, arb(1)/2, arb(1447)/1000, arb(456)/100000),
        (6, arb(1)/4, arb(3644)/1000, arb(287)/100000),
    ):
        constant = shell_constant(rate, rays, cutoff)
        assert constant < bound
        assert rate**2*derivative/(36*bound.sqrt()) > margin
        print("rays", rays, "support constant", constant, "gain coefficient", margin)


if __name__ == "__main__":
    main()
