"""Directed first--second Gaussian moment bounds in fixed planar directions.

The rows contain the raw Hermite moments of the three labels in the order
x, y, (x^2-1)/sqrt(2), xy, (y^2-1)/sqrt(2). All directions are normalized
before applying the standard-Gaussian inequalities.
"""

from bisect import bisect_right
from fractions import Fraction
from functools import lru_cache

from flint import arb, ctx


_MEAN_BITS = 14
_SLOPE_BITS = 5
_SUPPORT_BITS = 42
_DIRECTIONS = (
    (1, 0), (0, 1), (1, 1), (1, -1), (2, 1), (2, -1), (1, 2), (1, -2),
    (3, 1), (3, -1), (1, 3), (1, -3), (4, 7), (4, -7),
)


def _floor_scaled(point, bits):
    mantissa, exponent = point.man_exp()
    shift = int(exponent) + bits
    return int(mantissa) << shift if shift >= 0 else int(mantissa) >> -shift


def _normal_pdf(x):
    return (-x*x/2).exp() / (2*arb.pi()).sqrt()


def _normal_cdf(x):
    scaled = x/arb(2).sqrt()
    return (-scaled).erfc()/2 if x < 0 else (1 + scaled.erf())/2


def _mean_index_cap():
    c = arb(3)/7
    bound = _normal_pdf(c) + c*(arb(1)/3 - (1 - _normal_cdf(c)))
    return -_floor_scaled(-bound.upper(), _MEAN_BITS)


def _support_intercept(p, slope):
    """Lower bound for the intercept of a supporting line of slope `slope`.

    The bracket only proposes a width. Every chosen width gives a valid
    inequality, including if bisection stops at an ambiguous comparison.
    """
    center = slope/2
    lo, hi = arb(0), center + 2
    for _ in range(34):
        half = (lo + hi)/2
        mass = _normal_cdf(center + half) - _normal_cdf(center - half)
        if mass < p:
            lo = half
        elif mass > p:
            hi = half
        else:
            break
    a, b = center - half, center + half
    # For q(z)=(z-a)(z-b), v-(a+b)m+ab p >= E min(q(Z),0).
    mass = _normal_cdf(b) - _normal_cdf(a)
    intercept = (1 + a*b)*mass - a*b*p - b*_normal_pdf(a) + a*_normal_pdf(b)
    return _floor_scaled(intercept.lower(), _SUPPORT_BITS)


def _sample_hull(lines, last_index):
    """Evaluate the exact upper hull on the dyadic mean grid."""
    starts, hull = [], []
    for slope, intercept in lines:
        while hull:
            old_slope, old_intercept = hull[-1]
            contact = Fraction(old_intercept - intercept, slope - old_slope)
            if len(hull) == 1 or contact > starts[-1]:
                break
            hull.pop()
            starts.pop()
        starts.append(contact if hull else None)
        hull.append((slope, intercept))
    result = []
    for i in range(last_index + 1):
        j = bisect_right(starts, i, 1) - 1
        slope, intercept = hull[j]
        result.append(slope*i + intercept)
    return tuple(result)


@lru_cache(maxsize=1)
def _moment_table():
    with ctx.workprec(96):
        cap = _mean_index_cap()
        slope_indices = (*range(97), *range(100, 257, 4), *range(272, 385, 16))
        tables = []
        for p in (arb(1)/3, arb(2)/3):
            lines = []
            for index in slope_indices:
                slope = arb(index)/(1 << _SLOPE_BITS)
                scaled_slope = index << (_SUPPORT_BITS - _SLOPE_BITS - _MEAN_BITS)
                lines.append((scaled_slope, _support_intercept(p, slope)))
            tables.append(_sample_hull(lines, cap))
        unit = 1 << _SUPPORT_BITS
        return tuple((arb(lo)/unit, arb(unit - complement)/unit)
                     for lo, complement in zip(*tables))


def projected_second_moment_bounds(abs_mean_lower):
    """Bounds (lo, hi) for v given a lower bound on |m|, or None if infeasible.

    The bounds are exact dyadics, rounded outwards by the finite support bank.
    Absence of rejection when the lower bound is within one mesh cell of
    the centroid cap is deliberate.
    """
    mean = Fraction(abs_mean_lower)
    index = max(0, (mean.numerator << _MEAN_BITS) // mean.denominator)
    table = _moment_table()
    return table[index] if index < len(table) else None


@lru_cache(maxsize=1)
def _direction_weights():
    with ctx.workprec(96):
        sqrt2 = arb(2).sqrt()
        weights = []
        for a, b in _DIRECTIONS:
            q = a*a + b*b
            root = arb(q).sqrt()
            weights.append((a/root, b/root, sqrt2*a*a/q, arb(2*a*b)/q, sqrt2*b*b/q))
        return tuple(weights)


def projected_mean_bounds(centroids):
    """Bounds from the centroid boxes, in direction-major order."""
    table = _moment_table()
    result = []
    for u, w, *_ in _direction_weights():
        bounds = []
        for row in centroids:
            index = _floor_scaled((u*row[0] + w*row[1]).abs_lower(), _MEAN_BITS)
            if index >= len(table):
                return None
            bounds.append(table[index])
        result.append(tuple(bounds))
    return tuple(result)


def projected_second_moment_ranges(head):
    """Projected raw second-moment boxes, in direction-major order."""
    p = arb(1)/3
    return tuple(tuple(p + a*row[2] + b*row[3] + c*row[4] for row in head)
                 for _, _, a, b, c in _direction_weights())


def projected_moment_reason(head, *, mean_bounds=None, second_ranges=None):
    """Test sharp one-label bounds and the exact sum of projected moments."""
    if mean_bounds is None:
        mean_bounds = projected_mean_bounds(head)
    if mean_bounds is None:
        return "projected-centroid-cap"
    if second_ranges is None:
        second_ranges = projected_second_moment_ranges(head)
    for allowed, predicted in zip(mean_bounds, second_ranges):
        lows, highs = [], []
        for (lo, hi), value in zip(allowed, predicted):
            lo, hi = max(lo, value.lower()), min(hi, value.upper())
            if lo > hi:
                return "projected-centroid-square"
            lows.append(lo)
            highs.append(hi)
        if sum(lows) > 1 or sum(highs) < 1:
            return "projected-label-square-sum"
    return None


_PROJECTED_FORMS = tuple(
    tuple(tuple((3*i + j, c) for j, c in enumerate((a*a, 2*a*b, b*b)) if c)
          for i in range(3)) for a, b in _DIRECTIONS
)
_LABEL_SUM_FORMS = tuple(tuple((3*i + j, 1) for i in range(3)) for j in range(3))


def projected_propagation_bounds(mean_bounds):
    """Scale the fixed-direction cuts for integer interval propagation."""
    unit = 1 << _SUPPORT_BITS
    result = []
    for (a, b), forms, allowed in zip(_DIRECTIONS, _PROJECTED_FORMS, mean_bounds):
        scale = a*a + b*b
        for form, (lo, hi) in zip(forms, allowed):
            low = scale*(3*_floor_scaled(lo, _SUPPORT_BITS) - unit)
            high = scale*(3*_floor_scaled(hi, _SUPPORT_BITS) - unit)
            result.append((form, low, high))
    result.extend((form, 0, 0) for form in _LABEL_SUM_FORMS)
    return tuple(result)


def projected_second_moment_box(head):
    """Box for 3*2^bits times the centered second-moment matrices."""
    root = arb(2).sqrt()
    lows, highs = [], []
    for row in head:
        for value in (3*root*row[2], 3*row[3], 3*root*row[4]):
            lows.append(_floor_scaled(value.lower(), _SUPPORT_BITS))
            highs.append(-_floor_scaled(-value.upper(), _SUPPORT_BITS))
    return tuple(lows), tuple(highs)


def projected_propagation_reason(bounds, box, passes=2):
    """Contract the projected linear inequalities and exact label sums."""
    lows, highs = map(list, box)
    for _ in range(passes):
        for form, bound_lo, bound_hi in bounds:
            terms = tuple((c*lows[j], c*highs[j]) if c > 0 else
                          (c*highs[j], c*lows[j]) for j, c in form)
            total_lo = sum(term[0] for term in terms)
            total_hi = sum(term[1] for term in terms)
            if total_lo > bound_hi or total_hi < bound_lo:
                return "projected-square-propagation"
            for (j, c), (term_lo, term_hi) in zip(form, terms):
                lower = bound_lo - total_hi + term_hi
                upper = bound_hi - total_lo + term_lo
                if c < 0:
                    lower, upper = upper, lower
                lows[j] = max(lows[j], lower // c)
                highs[j] = min(highs[j], -(-upper // c))
                if lows[j] > highs[j]:
                    return "projected-square-propagation"
    return None
