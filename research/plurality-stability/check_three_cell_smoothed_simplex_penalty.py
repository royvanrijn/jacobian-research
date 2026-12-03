"""Directed bounds for the regular simplex's integrated conditional score penalty."""

from math import factorial

from flint import arb, ctx


def lower_bounds():
    ctx.prec = 64
    pi = arb.pi()
    phi0 = (2*pi).rsqrt()
    sqrt2 = arb(2).sqrt()
    scale = arb(3).sqrt()/2
    tail = arb(2)**(-20)
    coefficients = {m: arb(1)/(2**m*factorial(m)) for m in range(2, 18)}

    def density(x):
        return phi0*(-x*x/2).exp()

    def cdf(x):
        return (-x/sqrt2).erfc()/2

    def threshold_probabilities(b, d):
        u, v = b.mid(), d.mid()
        correction = arb(1)/2
        old_u, old_v = arb(1), arb(1)
        hermite_u, hermite_v = u, v
        for degree in range(2, 18):
            correction += hermite_u*hermite_v*coefficients[degree]
            old_u, hermite_u = hermite_u, u*hermite_u-(degree-1)*old_u
            old_v, hermite_v = hermite_v, v*hermite_v-(degree-1)*old_v
        middle = cdf(u)*cdf(v)+density(u)*density(v)*correction
        width = tail+phi0*(b.rad()+d.rad())
        at_middle = (middle-tail).lower().union((middle+tail).upper())
        on_rectangle = (middle-width).lower().union((middle+width).upper())
        return at_middle, on_rectangle

    def label_moments(b, d, p):
        a = density(b)*cdf((d-b/2)/scale)
        c = density(d)*cdf((b-d/2)/scale)
        length = (a*a+c*c+a*c).sqrt()
        quantile = (2*p-1).erfinv()*sqrt2
        return a, c, length, quantile, density(quantile)

    def label_penalty_lower(b, d):
        p_mid, p = threshold_probabilities(b, d)
        if not (p > 0 and p < 1):
            return arb(0)
        _, _, m_mid, _, i_mid = label_moments(b.mid(), d.mid(), p_mid)
        value = p_mid*(1-p_mid)*(1-m_mid/i_mid)
        a, c, norm, quantile, isoperimetric = label_moments(b, d, p)
        if not (norm > 0 and isoperimetric > 0):
            return arb(0)
        mixed = density(b)*density((d-b/2)/scale)/scale
        bb = -b*a-mixed/2
        dd = -d*c-mixed/2
        norm_b = ((a+c/2)*bb+(c+a/2)*mixed)/norm
        norm_d = ((a+c/2)*mixed+(c+a/2)*dd)/norm
        factor = (1-2*p)*(1-norm/isoperimetric)
        derivative_b = factor*a-p*(1-p)*(norm_b/isoperimetric
                                         +norm*quantile*a/isoperimetric**2)
        derivative_d = factor*c-p*(1-p)*(norm_d/isoperimetric
                                         +norm*quantile*c/isoperimetric**2)
        bound = (value-abs(derivative_b)*b.rad()-abs(derivative_d)*d.rad()).lower()
        return bound if bound > 0 else arb(0)

    radial_bins, angular_bins = 240, 140
    angular = []
    for j in range(angular_bins):
        angle = (pi*j/(3*angular_bins)).union(pi*(j+1)/(3*angular_bins))
        angular.append([
            [(angle-2*pi*i/3+sign*pi/6).cos() for sign in (-1, 1)]
            for i in range(3)
        ])
    # The radial variance of sx/h is r/(1-r).
    inverse_variances = (arb(1)/9, arb(1)/19)
    bounds = [arb(0), arb(0)]
    for j in range(radial_bins):
        lo, hi = arb(3)*j/radial_bins, arb(3)*(j+1)/radial_bins
        radius = lo.union(hi)
        cost = sum(label_penalty_lower(cos_b*radius, cos_d*radius)
                   for labels in angular for cos_b, cos_d in labels)/angular_bins
        for i, inverse_variance in enumerate(inverse_variances):
            mass = (-inverse_variance*lo*lo/2).exp()-(-inverse_variance*hi*hi/2).exp()
            bounds[i] += cost*mass
    return bounds


if __name__ == "__main__":
    bounds = lower_bounds()
    for rate, bound, floor in zip(("9/10", "19/20"), bounds, (25949, 12765)):
        if not bound > arb(floor)/10**7 > arb(1)/800:
            raise ValueError(f"The simplex penalty at {rate} missed the stated floor")
        print(rate, "integrated simplex penalty lower bound", bound.lower())
