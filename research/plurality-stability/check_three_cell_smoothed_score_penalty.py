"""Directed evaluation of the smoothed three-score perimeter penalty."""

from fractions import Fraction

from flint import arb, ctx

from check_three_cell_signed_contact_band import simplex_values


def upper_tail(x):
    return (x/arb(2).sqrt()).erfc()/2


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
    for rate in (Fraction(9, 10), Fraction(19, 20)):
        r = arb(rate.numerator)/rate.denominator
        stability, _, _ = simplex_values(rate)
        scale = (pi*r/(1-r)).sqrt()/2
        upper = (scale*(1-stability)).upper()
        weight = (scale*penalty).lower()
        print(rate, "smoothed perimeter upper", upper,
              "penalty multiplier for blended mass", weight)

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
