"""Directed constants for the weighted reflection-inversion estimate."""
from flint import arb, ctx


def main():
    ctx.prec = 100
    lower_r = arb(9) / 10
    upper_r = arb(91) / 100
    lower_d = 1 - upper_r**2
    upper_d = 1 - lower_r**2
    angle_cosine = arb(21) / 50
    assert (13 * arb.pi() / 36).cos() > angle_cosine
    assert lower_r * angle_cosine > arb(3) / 8
    assert (upper_r * angle_cosine - arb(3) / 8) * (arb(9) / 2) < arb(1) / 8
    assert upper_r**2 * (1 - angle_cosine**2) / (2 * lower_d) < 2
    witness = (-(arb(3) / 8)**2 / (2 * lower_d)).exp() / (2304 * upper_d)
    assert witness > arb(1) / 1000
    reflection_slope = lower_r / (8 * upper_d)
    assert reflection_slope < arb(3) / 5
    assert reflection_slope * 2 / arb.pi() / (1 + arb(27) / 20) > arb(1) / 8

    for spill, radius, target in (
        (arb(7) / 10**25, arb(21) / 5, arb(1) / 2500),
        (arb(1) / 10**15, arb(3), arb(3) / 100),
    ):
        deficit = 4 * spill
        bound = (
            2 * spill + (-radius**2 / 2).exp()
            + (144 * 8000 * deficit * (radius**2).exp() / (arb.pi() * radius))**(arb(1) / 3)
            + (13000 * deficit).sqrt()
        )
        assert bound < target, bound
        print("Spill", spill, "certifies distance below", bound)

    first = 9 / (8 * arb.pi())
    second = 9 / (16 * arb.pi()**2)
    a1 = (1 + arb(3).sqrt()) / 3
    loss = lower_r * first * (1 - a1**2) + lower_r**2 * second * arb(5) / 9
    assert loss > arb(8) / 100
    print("Two-mode loss of the three rotated cones at the hemispheric edge:", loss)


if __name__ == "__main__":
    main()
