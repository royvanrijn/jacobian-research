"""Directed constants for the linear calibrated core surface-row estimate."""

from flint import arb, ctx


def main():
    ctx.prec = 100
    step = arb("0.01")
    pi = arb.pi()
    h_min = arb("0.4")
    assert (1 - arb("0.91")**2).sqrt() > h_min
    assert (3 + 6 * arb("0.17")) * arb("0.91") / (2 * pi) < arb("0.60")
    assert arb(11).sqrt() * arb("0.60") < 2
    hessian = (arb(21) / 20) * (step**2 / 2).exp() / (2 * pi)
    hessian *= pi.sqrt() * (3 + step**2) + 4 * step
    assert hessian < arb("0.91")
    assert 18 * step / (2 * pi) < arb("0.029")
    assert 6 * step / (2 * pi) < arb("0.01")
    assert arb(40) / 3 + arb("19.11") + arb("0.029") < 33
    assert 4 * arb("1.119") > arb("3.678") + 175 * step**3 / 4

    for radius, exit_error in ((arb(1) / 1500, arb(0)), (arb(1) / 2000, arb(1) / 25000)):
        core = radius * exit_error / 2
        coefficient = arb("0.04") - arb("1.2") * radius / h_min
        assert coefficient > 0
        energy = (
            175 * radius**4 / 4 + 33 * radius**3 / h_min**2
            + arb("1.21") * core + 2 * radius / h_min * (6 * radius * core).sqrt()
        ) / coefficient
        distance = arb("1.25") * radius**2 + arb("0.31") * energy.sqrt()
        assert distance < arb("0.0004")
        print("Core radius", radius, "exit squared error", exit_error, "distance", distance)


if __name__ == "__main__":
    main()
