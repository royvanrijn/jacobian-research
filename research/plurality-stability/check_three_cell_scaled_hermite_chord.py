"""Directed correlation interpolation with a cap on the second Hermite weight."""
from fractions import Fraction

from flint import arb, ctx


QUADRATIC_CAP = Fraction(137, 500)
CURVATURE = Fraction(1009, 1000)


def enclose(number):
    number = Fraction(number)
    return arb(number.numerator) / number.denominator


def simplex_terms(rate):
    """Centered stability and its first two derivatives."""
    y = (-rate).acos()
    z = (rate / 2).acos()
    d = (1 - rate**2).sqrt()
    e = (1 - rate**2 / 4).sqrt()
    factor = 3 / (4 * arb.pi()**2)
    value = factor * (y**2 - z**2)
    first = factor * (2 * y / d + z / e)
    second = factor * (
        2 / d**2 + 2 * rate * y / d**3 - 1 / (2 * e**2)
        + rate * z / (4 * e**3)
    )
    return value, first, second


def verify_quadratic_cap():
    low_quantile = 2 * (arb(3) / 2).log() / 3
    high_quantile = arb(3).log() / 3
    radial = low_quantile**2 + (high_quantile - low_quantile)**2 + high_quantile**2
    angular = 9 / (16 * arb.pi()**2)
    assert radial + angular < enclose(QUADRATIC_CAP)
    return radial + angular


def verify_curvature(left, right, cap=CURVATURE, panels=64):
    upper = arb(0)
    for index in range(panels):
        lo = enclose(left + (right - left) * index / panels)
        hi = enclose(left + (right - left) * (index + 1) / panels)
        rate = lo.union(hi)
        value, first, second = simplex_terms(rate)
        estimate = (
            second - 3 * first / rate + 3 * value / rate**2 + enclose(QUADRATIC_CAP)
        ) / (4 * rate**3)
        assert estimate < enclose(cap), (index, estimate)
        upper = max(upper, estimate.upper())
    return upper


def verify_scaled_chord(left, right, left_margin, right_margin, cap=CURVATURE):
    """Check sufficient endpoint margins after converting to the r-squared coordinate."""
    assert 0 < left < right < 1 and left_margin >= 0 and right_margin >= 0
    charge = enclose(cap * (right**2 - left**2)**2 / 2)
    paid = (enclose(left_margin / left).sqrt() + enclose(right_margin / right).sqrt())**2
    assert paid > charge, (paid, charge)
    return (paid - charge).lower()


def verify_piecewise_scaled_chord(rates, caps, left_margin, right_margin, panels=512):
    """Integrate the verified curvature majorant in the r-squared coordinate."""
    assert len(rates)==len(caps)+1 and all(cap>0 for cap in caps)
    assert 0<rates[0]<rates[-1]<1 and left_margin>=0 and right_margin>=0
    left,right=rates[0],rates[-1]
    knots=tuple(r*r-left*left for r in rates)
    end=knots[-1]
    integrated=Fraction(0)
    for x,y,r,s,cap in zip(knots[:-1],knots[1:],rates[:-1],rates[1:],caps,strict=True):
        assert x<y
        verify_curvature(r,s,cap,panels)
        integrated+=cap*((end-x)**2-(end-y)**2)/2

    value=left_margin/left
    target=right_margin/right
    slope=(target-value-integrated)/end
    lower=value
    for x,y,cap in zip(knots[:-1],knots[1:],caps,strict=True):
        width=y-x
        minimizer=min(width,max(Fraction(0),-slope/cap))
        lower=min(lower,value+slope*minimizer+cap*minimizer**2/2)
        value+=slope*width+cap*width**2/2
        slope+=cap*width
    assert value==target
    assert lower>0,lower
    return lower


def verify_d900_piecewise_chord(left_margin,right_margin):
    rates=tuple(Fraction(".892")+i*Fraction(".0035") for i in range(9))
    caps=tuple(map(Fraction,("1.209","1.269","1.334","1.406","1.485","1.572","1.669","1.777")))
    verify_quadratic_cap()
    return verify_piecewise_scaled_chord(rates,caps,left_margin,right_margin)


def verify_no_left_uniform_margin(left, right, right_margin):
    """Use the transformed simplex tangent with only pointwise strict left loss."""
    assert 0 < left < right < 1 and right_margin > 0
    verify_quadratic_cap()
    a, b = map(enclose, (left, right))
    cap = enclose(QUADRATIC_CAP)
    va, first, _ = simplex_terms(a)
    vb, _, _ = simplex_terms(b)
    fa, fb = va/a-cap*a, vb/b-cap*b
    slope = (a*first-va-cap*a*a)/(2*a**3)
    debit = b*(fb-fa-(b*b-a*a)*slope)
    assert debit < enclose(right_margin)
    return debit.upper()


def main():
    ctx.prec = 100
    debit=verify_no_left_uniform_margin(Fraction(".892"),Fraction(".920"),Fraction(".001568"))
    print("Pointwise-left .892–.920 tangent debit:",debit.str(14),flush=True)
    print("Uniform second-degree cap:", verify_quadratic_cap())
    left, right = Fraction(".880"), Fraction(".881")
    print("Curvature in the squared-rate coordinate:", verify_curvature(left, right))
    left_margin = Fraction(".0000006")
    for end, right_margin in (
        (".88066", "0"),
        (".88075", ".0000000111"),
        (".88085", ".00000005"),
        (".881", ".00000016"),
    ):
        surplus = verify_scaled_chord(left, Fraction(end), left_margin, Fraction(right_margin))
        print("Conditional join at", end, "requires margin", right_margin, "and pays surplus", surplus)

    surplus=verify_d900_piecewise_chord(Fraction(".000126126"),Fraction(".000900"))
    assert surplus>Fraction(".00000924")
    print("D900 piecewise chord minimum",float(surplus),flush=True)


if __name__ == "__main__":
    main()
