#!/usr/bin/env python3
"""Directed near-.90 winner charts, transfer depths, and central triple."""
from flint import arb, ctx


def main():
    ctx.prec = 160
    one = arb(1)
    a, b = arb(".90"), arb(".91")
    d = arb(3) / 200000
    sa, sb = (one - a*a).sqrt(), (one - b*b).sqrt()
    phi0 = 1 / (2 * arb.pi()).sqrt()

    def phi(x):
        return phi0 * (-x*x/2).exp()

    def cdf(x):
        return ((x/arb(2).sqrt()).erf() + 1)/2

    def tail(x):
        return (x/arb(2).sqrt()).erfc()/2

    def contrast_error(r2):
        return d * (r2/2).exp() / (sb*sb)

    def transfer_gap(r2):
        return 16*d + contrast_error(r2)

    def contrast_derivative_error(r2, depth):
        return 2*contrast_error(r2)*(depth+(-one/2).exp()/sb)

    def universal_floor(t):
        return (cdf(2*a*t/sa)-one/2)/2

    def quadrant_floor(z,t):
        return cdf(a*z/sa)*(2*cdf(a*t/sa)-1)

    own_score_floor = one/3 - 32*d/3
    z_wide = arb(".98")
    collar_height = arb(".20")
    collar_radius2 = 16+collar_height**2
    endpoint_margin = quadrant_floor(z_wide,collar_height)-transfer_gap(collar_radius2)
    assert endpoint_margin > arb(".047")
    spectator_on_collar = tail(a*z_wide/sa) + contrast_error(collar_radius2)/2
    assert spectator_on_collar < arb(".16") and own_score_floor > arb(".333")

    def collar_derivative(height):
        radius2 = 16+height**2
        slab_derivative = 2*a/sa*phi(b*height/sb) - 2*phi0*b/sb*tail(a*z_wide/sa)
        return slab_derivative - contrast_derivative_error(radius2,height)

    derivative_margin = collar_derivative(collar_height)
    wide_derivative_margin = collar_derivative(arb(".35"))
    assert derivative_margin > arb(".57")
    assert wide_derivative_margin > arb(".18")
    assert tail(a*z_wide/sa)+contrast_error(16+arb(".35")**2)/2 < own_score_floor

    assert 75*d < arb(".005")
    assert transfer_gap(arb(9)) < universal_floor(arb(".2"))
    b3_depth_margin = quadrant_floor((4-arb(".2")**2).sqrt(),arb(".005")) - transfer_gap(arb(9))
    assert b3_depth_margin > arb(".00014")
    b4_depth_margin = quadrant_floor(arb("1.6"),arb(".17")) - transfer_gap(arb(16))
    assert b4_depth_margin > arb(".0139")
    assert transfer_gap(arb(16)) < one/2-2*tail(a*arb("1.2")/sa)

    angular_depth = arb(3).sqrt()*arb("2.85")/2
    angular_margin = own_score_floor - tail(a*angular_depth/sa)-contrast_error(arb(16))/2
    assert angular_margin > arb(".20")

    triple_ball = arb(".01")
    jmin = a/sa*3/(4*arb.pi().sqrt())
    hess = 2*b*b/(sb*sb)
    row_error = contrast_derivative_error(triple_ball**2,triple_ball)
    contraction = (hess*triple_ball+arb(2).sqrt()*row_error)/jmin
    center_displacement = arb(2).sqrt()*transfer_gap(arb(0))/jmin
    assert jmin > arb(".87") and contraction < arb(".12")
    assert center_displacement < arb(".00054")
    assert center_displacement+contraction*triple_ball < triple_ball
    assert transfer_gap(arb(1)) < universal_floor(arb(3).sqrt()*triple_ball/2)
    assert tail(arb(3).sqrt()*a/(2*sa))+contrast_error(arb(16))/2 < own_score_floor
    radial_map_error = arb(".00054")/triple_ball + arb(".12")
    assert radial_map_error + arb(".12")*(1+radial_map_error)/(1-arb(".12")) < 1

    hsmall = arb(".0012")
    z_small = arb(".008")
    rsmall2 = one + hsmall*hsmall
    assert transfer_gap(arb(1)) < universal_floor(hsmall)
    assert quadrant_floor(z_small,hsmall) > transfer_gap(rsmall2)
    spectator_depth = arb(3).sqrt()*z_small/2-hsmall/2
    assert universal_floor(spectator_depth) > transfer_gap(rsmall2)
    small_deriv = a/sa*phi(b*hsmall/sb)-contrast_derivative_error(rsmall2,hsmall)
    assert small_deriv > arb(".82")
    assert z_small*z_small+hsmall*hsmall < triple_ball*triple_ball
    assert (triple_ball*triple_ball-hsmall*hsmall).sqrt() > z_small
    assert (one-arb(".17")**2).sqrt() > z_wide

    # Compare z + h h' with zero using implicit differentiation.
    tangent_coef = b*b/(arb.pi()*sb*sb)
    tangent_small = contrast_derivative_error(rsmall2,one)+tangent_coef*hsmall
    assert hsmall*tangent_small/small_deriv < z_small
    tangent_near = contrast_derivative_error(4+collar_height**2,arb(2))+tangent_coef*collar_height
    tangent_far = contrast_derivative_error(collar_radius2,arb(4))+tangent_coef*collar_height
    assert collar_height*tangent_near/derivative_margin < z_wide
    assert collar_height*tangent_far/derivative_margin < 2
    assert tail(a/(2*sa))+contrast_error(arb(16))/2 < arb(".29") < own_score_floor

    print("Pair endpoint gap:", endpoint_margin.lower())
    print("Pair normal derivative (|t|<=.20):", derivative_margin.lower())
    print("Pair normal derivative (|t|<=.35):", wide_derivative_margin.lower())
    print("B3 depth exclusion gap:", b3_depth_margin.lower())
    print("B4 depth and angular exclusion gaps:", b4_depth_margin.lower(), angular_margin.lower())
    print("Narrow collar normal derivative:", small_deriv.lower())
    print("Central contraction:", contraction.upper())
    print("Central displacement:", center_displacement.upper())


if __name__ == "__main__":
    main()
