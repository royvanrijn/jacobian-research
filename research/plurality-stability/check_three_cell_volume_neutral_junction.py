"""Directed scalar checks for the volume-neutral Gaussian tripod comparison."""

import json

from flint import arb, ctx

from check_three_cell_quantitative_junction import normal_cdf, normal_pdf


def main():
    ctx.prec = 112
    one = arb(1)
    pi = arb.pi()
    root_two = arb(2).sqrt()
    root_three = arb(3).sqrt()
    phi0 = normal_pdf(arb(0))

    # The radial moments after replacing the exponent by .025+.005 t^2.
    variance = arb(99)/100
    zeroth = 1/variance
    second = 2/variance**2
    first = (zeroth*second).sqrt()
    scale = (one/40).exp()
    assert scale*(zeroth+first/2)<2
    assert scale*(zeroth+first+second/4)<arb(7)/2
    assert root_two*arb("1.2e12")<2*10**12
    assert (-arb("0.01005")).exp()>arb(98)/100
    assert (one/100).exp()<arb(102)/100
    assert 3/root_two*arb(98)/100*arb(9)/10>arb(9)/5
    assert 3/root_two*arb(98)/100*arb(4)/5>arb(8)/5
    assert (arb(102)/100)*(2*pi/3)/(arb(8)/5)<2

    delta = arb("1e-15")
    exterior = arb("6e-14")
    inverse = arb(8000000)*6**3
    assert inverse*(40*delta+350*delta**2+4*exterior)<one/2000
    assert inverse*(350*arb("1e-8")**2+4*exterior)<one/2000
    assert 3*phi0*(one/10).tan()<(arb(5)/4)/10
    assert (pi/4-arb(3)/4)/6>one/200
    assert (one/16).sin()>one/20
    assert (-(1+arb("0.01")**2)/2).exp()/(2*pi)>arb(9)/100
    assert (-(1+(one/(20*root_two))**2)/2).exp()/(2*pi)>arb(9)/100
    assert arb(9)/100/(2*root_two)>one/120
    assert arb(9)/10000>(one/10)/120
    assert ((-one/2).exp()-(-arb(2)).exp())/3>one/10

    # Second pullback derivative, stationarity and separated cross repair.
    assert 64*(-arb(7)/4).exp()<12
    assert 16*52500*12<11000000
    assert (arb("2.2e7")+40*arb("2.56e9"))*arb("1.2e6")**2+arb("3.072e10")<arb("1.5e23")
    loss = arb("1.5e23")*arb("0.16")*arb("3e-23")**3
    repair_margin = one/(8000000*5**3)-loss
    assert (arb(225)*arb("3e-23")+arb("4e-14")+4*root_two*arb("2.56e9")*arb("3e-23"))/repair_margin<one/2000

    # Off-apex gradient and tie test.
    tail_radius = arb(15)/4
    row_error = arb("0.0037")
    assert pi/(3*40**2)>one/2000
    gaussian_error = 2*arb("1e-6")
    assert one/(4000*pi)+(tail_radius+1/tail_radius)*(-tail_radius**2/2).exp()+gaussian_error<row_error
    strong = 3*root_three/2*phi0*normal_cdf(-one/4)-3/root_two*row_error
    rank = 3/root_two*phi0*normal_cdf(-one/16)-2*root_two*row_error
    assert strong>arb(2)/5 and rank>arb(3)/8
    print(json.dumps({
        "radius_five_mass_error_radius": 9,
        "radius_five_centered_noise_length": "1e-8",
        "radius_five_interaction_allowance": "6e-14",
        "exterior_obstruction_coefficient": "1/120",
        "strong_monotonicity": strong.str(12),
        "triple_contrast_rank_margin": rank.str(12),
        "quadratic_repair_constant": "1.5e23",
    },sort_keys=True))


if __name__ == "__main__":
    main()
