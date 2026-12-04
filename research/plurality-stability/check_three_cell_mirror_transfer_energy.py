"""Verify the explicit cutoffs in the reflected transfer comparison."""
from flint import arb, ctx


def main():
    ctx.prec = 128
    a = arb(9)/10
    source_radius = arb(43)/100
    assert (arb(17).sqrt()+1)/12 < source_radius
    assert arb(1)/6-arb(3).sqrt()/24 > arb(1)/12
    source_mass = (-source_radius**2/2).exp()/288
    phi0 = 1/(2*arb.pi()).sqrt()
    branches = [(91, 4000, "9e-6"), (95, 50000, "2e-8")]
    for b_num, leakage_scale, target in branches:
        b = arb(b_num)/100
        assert arb(1)/leakage_scale < source_mass
        exponent = b*b*(arb(9)/4+source_radius**2)/(2*(1-b*b))
        kernel = a*(-exponent).exp()/(2*(1-a*a)**2)
        reserve = kernel*source_mass/(24*phi0)
        interaction = 2*(arb(9)/8).exp()/((1-b*b)*leakage_scale**2)
        assert reserve-interaction > arb(target)
        print("Upper rate", b, "directed mismatch margin", reserve-interaction)

    radius = arb(3)/2
    b = arb(19)/20
    d = 1-b*b
    c = (a*radius/(2*(1-a*a)).sqrt()).erf()/(2*radius)
    maximum = (radius**2/2).exp()/d
    derivative = 2*maximum*(radius+(-arb(1)/2).exp()/d.sqrt())
    m = arb(1)/500
    leakage_ratio = arb(1)/500
    unpaired_ratio = arb(1)/50
    numerator = 4*c-2*m*derivative-4*m*leakage_ratio*derivative
    ratio = numerator/(24*phi0)-2*maximum*(unpaired_ratio+leakage_ratio)**2
    assert numerator > 0 and ratio > arb(1)/100
    print("Small mixed-transfer mismatch margin", ratio)


if __name__ == "__main__":
    main()
