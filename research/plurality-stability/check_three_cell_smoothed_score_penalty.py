"""Directed evaluation of the smoothed three-score perimeter penalty."""

from fractions import Fraction

from flint import arb, ctx

from check_three_cell_signed_contact_band import simplex_values


def upper_tail(x):
    return (x/arb(2).sqrt()).erfc()/2


def check_priced_penalty(phi0, pi):
    def density_at_upper_quantile_bound(probability, argument):
        if not upper_tail(argument) < probability:
            raise ValueError("An upper quantile enclosure failed")
        return phi0*(-argument**2/2).exp()

    i_quarter = density_at_upper_quantile_bound(arb(1)/4, arb(27)/40)
    i_middle = density_at_upper_quantile_bound(arb(27)/100, arb(613)/1000)
    i_max = density_at_upper_quantile_bound(arb(12)/25, arb(51)/1000)
    i_center = density_at_upper_quantile_bound(arb(1)/3, arb(431)/1000)
    side = arb(3).sqrt()
    centroid_cap = 3*side*phi0/2
    center_penalty = arb(2)/9 * (3-centroid_cap/i_center)
    if not center_penalty > arb(3)/100:
        raise ValueError("The centered penalty is too small")
    if not i_quarter+i_middle+i_max-centroid_cap > arb(1)/100:
        raise ValueError("The truncated mass triangle gap is too small")

    loss = arb(49)/10000
    small_side, large_side = arb(7)/5, arb(41)/20
    side_error = (side/20).sqrt()
    if not (side-side_error > small_side and side+side_error < large_side):
        raise ValueError("Unpriced directional score separations failed")
    if not ((small_side**2-(large_side-small_side)**2)/(2*large_side**2)
            > arb(9)/50):
        raise ValueError("The angular mass estimate failed")
    if not (arb(12)/25-arb(1)/2+arb(3)/(10*pi) > arb(3)/40):
        raise ValueError("The excess label mass estimate failed")
    if not (phi0/80 > loss and (arb(3)/40)**2*small_side/(4*phi0) > loss):
        raise ValueError("The unpriced assignment loss is too small")
    boundary_gap = phi0+2*i_quarter-centroid_cap+loss
    if not (boundary_gap > arb(269)/100000
            and boundary_gap*3/(16*phi0) > arb(1)/800):
        raise ValueError("The joint blended-region penalty failed")
    print("Centered joint penalty lower", center_penalty.lower())
    return arb(1)/800


def main():
    ctx.prec = 128
    pi = arb.pi()
    threshold = arb(27)/40
    if not upper_tail(threshold) < arb(1)/4:
        raise ValueError("The fixed threshold misses the fourth upper quantile")

    # J at correlation -1/2 is a one-dimensional conditional integral.
    # After an outward quantile replacement the integrand is decreasing.
    step = arb(1)/512
    phi0 = 1/(2*pi).sqrt()
    tail = arb(0)
    for k in range(1, 3073):
        x = threshold+k*step
        tail += phi0*(-x*x/2).exp()*upper_tail((threshold+x/2)/(arb(3).sqrt()/2))
    lower = (tail*step).lower()
    penalty = (3*pi*lower**2/16).lower()
    if not penalty > 0:
        raise ValueError("The joint penalty is nonpositive")

    if not upper_tail(arb(9)/20) < arb(1)/3:
        raise ValueError("The barycenter quantile enclosure failed")
    if not pi*(-(arb(9)/20)**2/2).exp()/(2*arb(2).sqrt()) > 1:
        raise ValueError("The F-marginal derivative obstruction failed")
    if not 3/(2*(2*pi).sqrt()) > pi.sqrt()/3:
        raise ValueError("The raw marginal obstruction failed")

    max_h = arb(1)/arb(10).sqrt()
    leading_margin = (
        2-2*pi/(3*arb(3).sqrt())-max_h**2/3
        -2*pi*max_h/(6*arb(2).sqrt()*(1-max_h**2/2)**(arb(3)/2))
    )
    if not leading_margin > arb(1)/2:
        raise ValueError("The integrated rounding onset estimate failed")

    if not 3/(4*pi.sqrt())-(arb(1)/50).sqrt() > arb(1)/4:
        raise ValueError("The balance-repair moment derivative is too small")
    contraction = arb(2).sqrt()/4
    if not (4*arb(2).sqrt()/200+contraction/16 < arb(1)/16
            and 4*arb(2).sqrt()/(1-contraction) < 10):
        raise ValueError("The balance-repair contraction did not close")

    print("Conditional halfspace overlap lower", lower)
    print("Joint penalty lower at eta=1/4", penalty)
    priced_penalty = check_priced_penalty(phi0, pi)
    for rate in (Fraction(9, 10), Fraction(19, 20)):
        r = arb(rate.numerator)/rate.denominator
        stability, _, _ = simplex_values(rate)
        scale = (pi*r/(1-r)).sqrt()/2
        upper = (scale*(1-stability)).upper()
        weight = (scale*penalty).lower()
        print(rate, "smoothed perimeter upper", upper,
              "penalty multiplier for blended mass", weight)
        priced_weight = scale*priced_penalty
        floor = arb(332 if rate == Fraction(9, 10) else 482)/100000
        if not (priced_weight > floor and scale*(1-stability) > priced_weight):
            raise ValueError("The fixed-rate penalty comparison failed")
        print(rate, "new penalty multiplier for blended mass", priced_weight.lower())

        raw_rounding = 3*r.sqrt()/(2*(2*pi).sqrt())
        excess = raw_rounding-scale*(1-stability)
        blended_radius = 2*threshold*((1-r)/(3*r)).sqrt()
        retained = excess-blended_radius**3/3
        if not retained > 0:
            raise ValueError("The blended-core rounding obstruction failed")
        print(rate, "raw rounding excess", excess.lower(),
              "excess after changing the blended core", retained.lower())


if __name__ == "__main__":
    main()
