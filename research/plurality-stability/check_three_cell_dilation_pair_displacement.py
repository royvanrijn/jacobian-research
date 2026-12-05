"""Arb bounds for cyclic dilation using Gaussian pair displacement."""

from fractions import Fraction

from flint import arb, ctx


def outward(value):
    return arb(value.numerator) / value.denominator


def cyclic_unweighted(mass, curvature, cutoff):
    head = (3 - 5 * cutoff + curvature * cutoff**2) * mass
    tail = (2 * cutoff**3 + 10 * cutoff**2 + 24 * cutoff + 24)
    return head + curvature * (-cutoff).exp() * tail


def verify_laplace_dual(top, d, curvature):
    cutoff = 37
    decay = arb(59) / 1000
    price = arb(6820)

    # Concavity gives 1-exp(-decay*w) >= w*(1-exp(-decay)) on [0,1].
    linear = cutoff * (1 / d - arb(1) / 2)
    assert linear < price * (1 - (-decay).exp())
    width_limit = 2 * (1 + top) * cutoff
    grid = 40
    endpoint = 142
    assert width_limit < endpoint < 4 * cutoff
    for j in range(grid, endpoint * grid):
        w = outward(Fraction(j, grid)).union(outward(Fraction(j + 1, grid)))
        quartic = (cutoff * w - w**2 / 4) / d - cutoff * w / 2
        assert quartic + price * (-decay * w).exp() < price, j

    tail = cutoff**4 + 4 * cutoff**3 + 12 * cutoff**2 + 24 * cutoff + 24
    return 3 + arb(34) / 100 * price, curvature * (-arb(cutoff)).exp() * tail


def main():
    ctx.prec = 100
    lower = arb(9) / 10
    upper = arb(91) / 100
    d = 1 - upper**2
    curvature = upper**2 / d + d / 4
    dilation_factor = 2 + lower + 1 / lower
    cap = arb(1) / 40000000
    assert 5 * lower**2 > 4

    defect = arb(34) / 10**8
    mass = defect**2
    norm_ceiling = (288 * mass / (arb.pi() * lower))**(arb(1) / 3)
    log_ratio = (norm_ceiling / mass).log()
    assert log_ratio > 2
    assert curvature * 41 > 5
    spectral = dilation_factor * mass * (log_ratio / upper.log())**2
    unconditional = cyclic_unweighted(mass, curvature, arb(41)) + spectral
    assert unconditional < cap
    print("All actual maximizers, b <= 3.4e-7:", unconditional)

    mass = (arb(2) / 10**6)**2
    assert curvature * 36 > 5
    measured = cyclic_unweighted(mass, curvature, arb(36)) + 16 * dilation_factor * mass
    assert measured < cap
    print("With Y <= 16 b², b <= 2e-6:", measured)

    coefficient, tail = verify_laplace_dual(upper, d, curvature)
    mass = (arb(317) / 10**8)**2
    anchored = (coefficient + 16 * dilation_factor) * mass + tail
    assert anchored < cap
    print("With Y <= 16 b² and lower Laplace reserve .66, b <= 3.17e-6:", anchored)


if __name__ == "__main__":
    main()
