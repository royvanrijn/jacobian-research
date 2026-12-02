"""Directed Gaussian panel coefficients for coarse Mehler conic replay.

The grid uses exact quantile levels and includes the unbounded panels. All
real coefficients are Arb balls. Pair masses use finite correlation
quadrature. Joint local kernel covariances use finite spatial quadrature
with explicit bounds on the omitted infinite tails.
"""

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import product

from flint import acb, arb, ctx, fmpq
import numpy as np

from three_cell_signed_contact_panel_kernel import HERMITE_INDICES


@dataclass(frozen=True)
class DirectedRectangularGrid:
    """Panel arrays in x-major order and kernel matrices [target, source]."""

    rho: arb
    edges: np.ndarray
    rectangles: np.ndarray
    mass: np.ndarray
    features: np.ndarray
    feature_covariance: np.ndarray
    kernel_lo: np.ndarray
    kernel_hi: np.ndarray
    kernel_mean: np.ndarray
    kernel_joint: np.ndarray
    tail_gram: np.ndarray


def _rational(value):
    return arb(fmpq(value.numerator, value.denominator))


def _normal_cdf(point):
    if point == arb.neg_inf():
        return arb(0)
    if point == arb.pos_inf():
        return arb(1)
    return (-point/arb(2).sqrt()).erfc()/2


def _boundary_term(point, degree, normalizer):
    if not point.is_finite():
        return arb(0)
    return point**degree*(-point*point/2).exp()*normalizer


def _normal_moments(left, right, mass):
    """Conditional monomial moments on one quantile interval."""
    normalization = 1/(2*arb.pi()).sqrt()
    flux = [
        (_boundary_term(left, k, normalization)-_boundary_term(right, k, normalization))/mass
        for k in range(4)
    ]
    moments = [arb(1), flux[0]]
    for degree in range(2, 5):
        moments.append(flux[degree-1]+(degree-1)*moments[degree-2])
    return np.array(moments, dtype=object)


def _joint_threshold(a, b, rho):
    """Add the Plackett correlation integral to the independent CDF.

    For the bivariate density phi_u, differentiating gives
    partial_u phi_u = partial_x partial_y phi_u. Integrating the right
    side over the lower quadrant gives phi_u(a,b). The path from zero
    correlation therefore integrates a finite analytic function, even
    when the requested rectangle has an unbounded edge.
    """
    squared = a*a+b*b
    mixed = 2*a*b
    factor = rho/(2*arb.pi())

    def integrand(t, analytic):
        u = t*rho
        denominator = 1-u*u
        exponent = -(squared-u*mixed)/(2*denominator)
        return factor*exponent.exp()/denominator.sqrt(analytic=analytic)

    integral = acb.integral(integrand, 0, 1)
    if not integral.is_finite() or not integral.imag.contains(0):
        raise ArithmeticError("Could not enclose the Gaussian correlation integral")
    return integral.real


def _pair_masses(edges, levels, rho):
    """Exact bivariate rectangle masses enclosed by CDF differences."""
    n = len(levels)
    thresholds = np.empty((n, n), dtype=object)
    for i in range(n):
        for j in range(i, n):
            value = levels[i]*levels[j]
            if rho != 0 and 0 < i < n-1 and 0 < j < n-1:
                value += _joint_threshold(edges[i], edges[j], rho)
            thresholds[i,j] = thresholds[j,i] = value
    return (thresholds[1:,1:]-thresholds[1:,:-1]
            -thresholds[:-1,1:]+thresholds[:-1,:-1])


def _conditional_probability(point, a, b, rho, sigma):
    if point == arb.neg_inf():
        return arb(a == arb.neg_inf())
    if point == arb.pos_inf():
        return arb(b == arb.pos_inf())
    left = (a-rho*point)/sigma if a.is_finite() else a
    right = (b-rho*point)/sigma if b.is_finite() else b
    return _normal_cdf(right)-_normal_cdf(left)


def _kernel_ranges(edges, rho, mass):
    """Enclose the infimum and supremum of each smoothed interval indicator."""
    n = len(edges)-1
    lower, upper = (np.empty((n, n), dtype=object) for _ in range(2))
    if rho == 0:
        lower.fill(mass)
        upper.fill(mass)
        return lower, upper
    sigma = (1-rho*rho).sqrt()
    for i, (a, b) in enumerate(zip(edges[:-1], edges[1:], strict=True)):
        finite_target = a.is_finite() and b.is_finite()

        def value(point):
            return _conditional_probability(point, a, b, rho, sigma)

        for j, (left, right) in enumerate(zip(edges[:-1], edges[1:], strict=True)):
            first, last = value(left), value(right)
            lower[i,j] = first.min(last)
            if finite_target:
                # The only critical point of a finite interval probability is
                # its maximum, at the preimage of the interval midpoint.
                peak = (a+b)/(2*rho)
                if left.is_finite():
                    peak = peak.max(left)
                if right.is_finite():
                    peak = peak.min(right)
                upper[i,j] = value(peak)
            else:
                upper[i,j] = first.max(last)
    return lower, upper


@lru_cache(maxsize=8)
def directed_rectangular_grid(bins=4, rho=Fraction(3, 4), *, precision=96):
    """Return rigorous panel tables at a nonnegative rational correlation."""
    if type(bins) is not int or bins < 2:
        raise ValueError("The grid requires at least two bins per coordinate")
    rho = Fraction(rho)
    if not 0 <= rho < 1:
        raise ValueError("The grid requires 0 <= rho < 1")
    if precision < 32:
        raise ValueError("Panel tables require at least 32 bits of precision")
    with ctx.workprec(precision):
        rate = _rational(rho)
        levels = [_rational(Fraction(i, bins)) for i in range(bins+1)]
        edges = np.array([arb.neg_inf(), *(arb(2).sqrt()*(2*x-1).erfinv()
                          for x in levels[1:-1]), arb.pos_inf()], dtype=object)
        intervals = np.column_stack((edges[:-1], edges[1:]))
        panels = np.array(list(product(range(bins), repeat=2)))
        rectangles = intervals[panels]
        mass = np.full(bins*bins, levels[1]**2, dtype=object)

        conditional = np.array([_normal_moments(a, b, levels[1]) for a, b in intervals])
        coefficient = np.array(((arb(1), arb(0), arb(0)), (arb(0), arb(1), arb(0)),
                                (-1/arb(2).sqrt(), arb(0), 1/arb(2).sqrt())), dtype=object)
        indices = np.arange(3)
        monomial_gram = conditional[:, indices[:, None]+indices]
        gram = coefficient @ monomial_gram @ coefficient.T
        a, b = np.array(HERMITE_INDICES).T
        gx, gy = gram[panels[:, 0]], gram[panels[:, 1]]
        means = gx[:, a, 0]*gy[:, b, 0]
        second = gx[:, a[:, None], a]*gy[:, b[:, None], b]
        covariance = second-means[:, :, None]*means[:, None, :]

        joint1 = _pair_masses(edges, levels, rate)
        joint = np.kron(joint1, joint1)
        low1, high1 = _kernel_ranges(edges, rate, levels[1])
        moments = means*mass[:, None]
        rates = np.array([rate**int(degree) for degree in a+b], dtype=object)
        tail_gram = joint - (moments*rates) @ moments.T
        return DirectedRectangularGrid(rate, edges, rectangles, mass, means, covariance,
                                       np.kron(low1, low1), np.kron(high1, high1),
                                       joint/mass[None, :], joint, tail_gram)


def _kernel_hermite_moments(edges, levels, rho):
    """Conditional expectations of a smoothed interval times H_0, H_1, H_2."""
    n = len(edges)-1
    mass = levels[1]
    sigma = (1-rho*rho).sqrt()
    normalization = 1/(2*arb.pi()).sqrt()
    joint = _pair_masses(edges, levels, rho)
    results = np.empty((n, n, 3), dtype=object)
    intervals = list(zip(edges[:-1], edges[1:], strict=True))
    for j, (c, d) in enumerate(intervals):
        def derivative_moments(t):
            if not t.is_finite():
                return (arb(0), arb(0))
            # phi(x) phi((t-rho*x)/sigma)/sigma is the joint normal density.
            # Conditioning in the other order gives a truncated normal in x.
            mean = rho*t
            left = (c-mean)/sigma if c.is_finite() else c
            right = (d-mean)/sigma if d.is_finite() else d
            probability = _normal_cdf(right)-_normal_cdf(left)
            pdf = _boundary_term(t, 0, normalization)
            first = (mean*probability
                     + sigma*(_boundary_term(left, 0, normalization)
                              - _boundary_term(right, 0, normalization)))
            return pdf*probability, pdf*first

        edge_moments = [derivative_moments(t) for t in edges]
        for i, (a, b) in enumerate(intervals):
            low = _conditional_probability(c, a, b, rho, sigma)
            high = _conditional_probability(d, a, b, rho, sigma)
            left, right = edge_moments[i:i+2]
            results[i,j,0] = joint[i,j]/mass
            # Integration by parts with (phi)'=-x*phi and
            # (x*phi)'=-(x^2-1)*phi gives the other two Hermite moments.
            for k, scale in enumerate((arb(1), arb(2).sqrt())):
                boundary = (_boundary_term(c, k, normalization)*low
                            - _boundary_term(d, k, normalization)*high)
                results[i,j,k+1] = (boundary+rho*(left[k]-right[k]))/(mass*scale)
    return results


def _kernel_product_moments(edges, mass, rho):
    """Conditional second moments of all one-dimensional kernel directions."""
    n = len(edges)-1
    sigma = (1-rho*rho).sqrt()
    sqrt_two = arb(2).sqrt()
    normalization = 1/(2*arb.pi()).sqrt()
    cutoff = arb(12)
    tail = arb(0).union(_normal_cdf(-cutoff))
    intervals = list(zip(edges[:-1], edges[1:], strict=True))
    results = np.empty((n, n, n), dtype=object)
    for k, (c, d) in enumerate(intervals):
        left = c if c.is_finite() else -cutoff
        right = d if d.is_finite() else cutoff
        width = right-left
        if not width > 0:
            raise ValueError("The kernel covariance grid exceeds the spatial cutoff")
        tail_error = ((not c.is_finite())+(not d.is_finite()))*tail
        for i in range(n):
            for j in range(i, n):
                def smoothed(x, interval):
                    a, b = interval
                    lo = ((rho*x-a)/(sigma*sqrt_two)).erfc()/2 if a.is_finite() else 0
                    hi = ((rho*x-b)/(sigma*sqrt_two)).erfc()/2 if b.is_finite() else 1
                    return hi-lo

                def integrand(t, _analytic):
                    x = left+width*t
                    density = normalization*(-x*x/2).exp()
                    return width*density*smoothed(x, intervals[i])*smoothed(x, intervals[j])

                # The integrand in the exact parameter t is entire. Away from
                # this path, each omitted real tail is bounded by its Gaussian
                # mass because both kernel factors lie between zero and one.
                value = acb.integral(integrand, 0, 1)
                if not value.is_finite() or not value.imag.contains(0):
                    raise ArithmeticError("Could not enclose a Gaussian kernel product")
                results[i,j,k] = results[j,i,k] = (value.real+tail_error)/mass
    return results


def directed_joint_covariances(grid, *, precision=96):
    """Conditional Gram matrices of (H_1,...,H_5,K_0,...,K_{N-2}).

    Matrices are indexed by the source panel, and centered using its exact
    conditional means. Products across both coordinates factor by conditional
    independence. The omitted last kernel direction is determined by the
    identity sum_C K_C=1.
    """
    if precision < 32:
        raise ValueError("Panel tables require at least 32 bits of precision")
    with ctx.workprec(precision):
        bins = len(grid.edges)-1
        levels = [_rational(Fraction(i, bins)) for i in range(bins+1)]
        cross1 = _kernel_hermite_moments(grid.edges, levels, grid.rho)
        second1 = _kernel_product_moments(grid.edges, levels[1], grid.rho)
        panels = np.array(list(product(range(bins), repeat=2)))
        panel_count = len(panels)
        size = 5+panel_count-1
        out = np.empty((panel_count, size, size), dtype=object)
        targets_x, targets_y = panels[:-1].T
        a, b = np.array(HERMITE_INDICES[1:]).T
        for d, (x, y) in enumerate(panels):
            kernel_mean = grid.kernel_mean[:-1, d]
            cross = cross1[targets_x[:, None], x, a]*cross1[targets_y[:, None], y, b]
            second = (second1[targets_x[:, None], targets_x, x]
                      *second1[targets_y[:, None], targets_y, y])
            kernel_covariance = second-kernel_mean[:, None]*kernel_mean
            cross_covariance = cross-kernel_mean[:, None]*grid.features[d, 1:]
            out[d,:5,:5] = grid.feature_covariance[d,1:,1:]
            out[d,5:,:5] = cross_covariance
            out[d,:5,5:] = cross_covariance.T
            out[d,5:,5:] = kernel_covariance
        return out
