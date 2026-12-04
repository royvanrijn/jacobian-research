"""Verify the inner and outer mixed equal-width and half-binary palette bounds."""

from math import comb, factorial

from flint import arb, ctx

from check_three_cell_joint_radial_head import angular_operator_upper


def gaussian_cdf(z):
    return ((z/arb(2).sqrt()).erf()+1)/2


def angular_mean_upper(a):
    """Right/left rectangle enclosures for the mean normalized angular distance."""
    panels = 2048
    kernels = [(a*((arb.pi()*arb(j)/panels).cos()-1)).exp()
               for j in range(panels+1)]
    numerator = sum(arb(j+1)*kernels[j] for j in range(panels))/panels
    denominator = sum(kernels[1:])
    return (numerator/denominator).upper()


def outer_row(radius, low, high):
    dlo, dhi = 1-high**2, 1-low**2
    result = arb(0)
    for j in range(-24,17):
        z = arb(j)/8
        standard_deviation = dhi.sqrt() if j < 0 else dlo.sqrt()
        norm_lower = low*radius+z*standard_deviation
        if not norm_lower > 0:
            continue
        a = (low*radius*norm_lower/dhi).lower()
        next_cdf = gaussian_cdf(z+arb(1)/8) if j < 16 else arb(1)
        mass = next_cdf-gaussian_cdf(z)
        value = arb(1)/3-arb(5)/6*angular_mean_upper(a)
        if value > 0:
            result += mass*value
    return result.lower()


def centered_operator_upper(rate):
    pi = arb.pi()
    w0, w1 = rate-rate**5, rate**3-rate**5
    a = w0*(1-pi/4)
    b = w1*(1-pi/32)
    c2 = w0*w1*pi**2/128
    top_first = rate**5+(a+b+((a-b)**2+4*c2).sqrt())/2
    tail_odd = angular_operator_upper(rate)/4-2*rate/pi**2
    return (arb(2)/3*(rate**2/4+2*top_first/pi**2+tail_odd)).upper()


def inner_components(radius, low, high):
    dlo, dhi = 1-high**2, 1-low**2
    linear_row = (low*(arb.pi()/2).sqrt()*11/(12*arb.pi()**2*dhi.sqrt())
                  *(-high**2*radius**2/(2*dlo)).exp())
    fifth_moment = radius**5/(5*linear_row)
    rank = (high**2/(2*dlo))**2/(4*dlo)*fifth_moment
    linear = high/(dlo**2*arb.pi()**2)*radius**3/(3*linear_row)
    quadratic = (high/dlo)**2*(high*radius**2/dlo).exp()/(8*dlo)*fifth_moment
    return linear_row.lower(), rank.upper(), (linear+quadratic).upper()


def split_support_upper(inner, outer, low, high, inner_row, outer_row_lower, rank_inner, inner_rest):
    dlo = 1-high**2
    outer_mass = (-outer**2/2).exp()
    outer_first_mass = (1+outer**2/2)*outer_mass
    outside_radial = high**2+(1-high**2)*outer_mass
    outside_first = high**3+(high-high**3)*outer_first_mass
    tail_odd = angular_operator_upper(high)/4-2*high/arb.pi()**2
    outside_rest = (outside_radial/4+2*outside_first/arb.pi()**2+tail_odd)/outer_row_lower
    outer_mass_cost = outer_mass/outer_row_lower
    rank_outer = outer_mass_cost/(4*dlo)
    assert low**2*outer > high*inner
    cross_kernel = (-(low**2*outer**2-2*high*inner*outer)/(2*(1-low**2))).exp()/(2*dlo)
    cross = (rank_inner*rank_outer).sqrt()+cross_kernel*(inner/inner_row*outer_mass_cost).sqrt()
    a = arb(2)/3*(rank_inner+inner_rest)
    b = arb(2)/3*(rank_outer+outside_rest)
    c = arb(2)/3*cross
    return ((a+b+((a-b)**2+4*c**2).sqrt())/2).upper()



def cosine_moments(degree, row_difference):
    pi2 = arb.pi()**2
    coefficients = [arb(0) if row_difference else arb(1)/4]
    for frequency in range(1,degree+1):
        half_arc = arb(frequency%2)/(pi2*frequency**2)
        simplex = (arb(0) if frequency%3 == 0
                   else arb(9)/(4*pi2*frequency**2))
        coefficients.append(simplex-arb(4)/3*half_arc if row_difference else half_arc)
    return [sum(comb(m,j)*coefficients[abs(m-2*j)] for j in range(m+1))/2**m
            for m in range(degree+1)]


INNER_PRICES = (
    2126617929, 744274699, 412508670, 288895121, 234649335, 211271520,
    205093487, 210724055, 226202827, 251323022, 287014269, 335150630,
    398568116, 481216631, 588426894, 727300029, 907245176, 1140706411,
    1444137861, 1839307967, 2355042534, 3029554333, 3913558101,
    5074438426, 6601830266, 8615096338, 11273353251, 14788924529,
    19445403934,
)


def inner_trace_upper(radius, low, high, row_moments, kernel_moments):
    dlo, dhi = 1-high**2, 1-low**2
    exponent_low, exponent_high = low**2/(2*dhi), high**2/(2*dlo)
    row_series = [max(value.lower(),arb(0))*(low*(2/dhi).sqrt())**degree
                  *(arb(1)+arb(degree)/2).gamma()/factorial(degree)
                  for degree,value in enumerate(row_moments) if degree]
    weights = [max(value.upper(),arb(0))*(high/dlo)**degree/(factorial(degree)*dlo)
               for degree,value in enumerate(kernel_moments)]
    prices = [arb(value)/2**32 for value in INNER_PRICES]
    trace, total_mass = arb(0), arb(0)
    panels = 1800
    for j in range(panels):
        left, right = radius*j/panels, radius*(j+1)/panels
        g_low, g_high = (-exponent_high*right**2).exp(), (-exponent_low*left**2).exp()
        row_over_radius = g_low*sum(q*left**degree for degree,q in enumerate(row_series))
        assert row_over_radius > 0
        mass = (right-left)*(-left**2/2).exp()/row_over_radius
        total_mass += mass
        for degree,(weight,price) in enumerate(zip(weights,prices,strict=True)):
            feature_low = g_low*left**degree
            feature_high = g_high*right**degree
            difference = max(abs(feature_low-price).upper(),abs(feature_high-price).upper())
            trace += mass*weight*difference**2

    argument = high*radius**2/dlo
    tail_start = len(prices)
    assert argument < tail_start+1
    trace += (total_mass/(4*dlo)*argument**tail_start/factorial(tail_start)
              /(1-argument/(tail_start+1)))
    return (trace*arb(2)/3).upper()


def verify_inner_trace(low, high):
    intervals = 86
    row_moments = cosine_moments(40, row_difference=True)
    kernel_moments = cosine_moments(len(INNER_PRICES)-1, row_difference=False)
    margins = []
    for j in range(intervals):
        left = low+(high-low)*j/intervals
        right = low+(high-low)*(j+1)/intervals
        upper = inner_trace_upper(arb(69)/50,left,right,row_moments,kernel_moments)
        assert upper < arb(99)/100,(j,upper)
        margins.append(upper)
    print("Centered inner trace bound through physical radius 69/50", max(margins))


def main():
    ctx.prec = 100
    low, high = arb(8985)/10000,arb(9028)/10000
    inner = arb(2)/5
    row, rank, inner_rest = inner_components(inner, low, high)
    assert arb(2)/3*(rank+inner_rest) < arb(57)/100
    print("Small inner support normalized bound", (arb(2)/3*(rank+inner_rest)).upper())
    verify_inner_trace(low,high)

    outer = arb(3)/2
    lower = outer_row(outer, low, high)
    upper = centered_operator_upper(high)
    assert lower-upper > arb(6)/10000
    print("Outer support margin", (lower-upper).lower())

    inner, far = arb(21)/50, arb(27)/10
    row, rank, inner_rest = inner_components(inner, low, high)
    far_row = outer_row(far, low, high)
    split = split_support_upper(inner, far, low, high, row, far_row, rank, inner_rest)
    assert split < arb(49)/50
    print("Joint inner and far support normalized bound", split)


if __name__ == "__main__":
    main()
