"""Direct the integrated undamped extraction counterexample at r=37/50."""

from math import comb, factorial

from flint import arb, ctx


def verify():
    ctx.prec = 180
    ratio = arb(37) / 50
    radial_scale = 1 - ratio**2
    cuts = (0, 20, 38, 73, 91, 110, 114, 119, 120)
    labels = (1, 0, 2, 0, 1, 0, 2, 1)
    assert all(
        sum(right - left for left, right, label in zip(cuts[:-1], cuts[1:], labels, strict=True)
            if label == i) == 40
        for i in range(3)
    )
    cutoffs = [-(arb(120 - cut) / 120).log() / radial_scale for cut in cuts[:-1]]
    largest_order = 80
    pi = arb.pi()
    subtotal = arb(0)
    for n in range(2, largest_order + 1):
        shape = 1 + arb(n) / 2
        survival = [z.gamma_upper(shape, regularized=1) for z in cutoffs] + [arb(0)]
        differences = [left - right for left, right in zip(survival[:-1], survival[1:], strict=True)]
        same_label = sum(
            sum(mass for mass, label in zip(differences, labels, strict=True) if label == i)**2
            for i in range(3)
        )
        slack = arb(0)
        first_harmonic = 1 if n % 2 else 2
        for harmonic in range(first_harmonic, n + 1, 2):
            cosine = arb(1) if harmonic % 3 == 0 else -arb(1) / 2
            harmonic_slack = (9 * cosine / 2 - arb(1) / 2 - 4 * (-1)**harmonic) / (harmonic * pi)**2
            fourier_weight = arb(2)**(1 - n) * comb(n, (n - harmonic) // 2)
            slack += fourier_weight * harmonic_slack
        radial_weight = radial_scale * ratio**n * 2**n * shape.gamma()**2 / factorial(n)
        subtotal += radial_weight * slack * same_label

    next_order = largest_order + 1
    tail_upper = 2 * ratio**next_order * (next_order + 1 - next_order * ratio) / (1 - ratio)**2
    upper = subtotal + tail_upper
    assert upper < -arb("0.00011853"), upper
    return upper


if __name__ == "__main__":
    print("Integrated remainder upper bound", verify())
