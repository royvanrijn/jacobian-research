"""Directed constants for centered all-equal orbit replacement."""

from flint import arb, ctx


def orbit_kernel(z):
    return (z.exp() + 2 * (-z / 2).exp()) / 3


def gap(z, r):
    c1_squared = 27 / (4 * arb.pi()**2)
    return (c1_squared / 2 * (-(r + arb(1) / 4) * z).exp()
            - r**2 * z / 4 - (orbit_kernel(z) - 1) / z)


def main():
    ctx.prec = 100
    z = arb(39) / 100
    assert gap(z, arb(1)) > arb(7) / 1000
    print("Uniform positive replacement bracket for z <= .39:", gap(z, arb(1)))

    lower = arb(9) / 10
    upper = arb(91) / 100
    d_max = 1 - lower**2
    radius = arb(1) / 4
    z_max = upper * radius**2 / (1 - upper**2)
    gaussian_gain = lower / d_max**2 * gap(z_max, upper)
    assert gaussian_gain > arb(9) / 5
    exterior = arb(13) / 5
    mass = arb(1) / 1000
    gap_per_mass = gaussian_gain * arb(8) / 9 * mass**2
    exterior_per_mass = 2 * (-(exterior - upper * radius)**2 / (2 * d_max)).exp()
    assert gap_per_mass > exterior_per_mass
    print("Moat comparison per unit mass:", gap_per_mass, ">", exterior_per_mass)


if __name__ == "__main__":
    main()
