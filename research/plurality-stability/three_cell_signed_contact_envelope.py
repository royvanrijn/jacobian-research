"""Directed Gaussian integral of the upper envelope of three quadratics."""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import isqrt

from flint import arb, ctx, fmpq


def _number(q):
    return arb(fmpq(q.numerator, q.denominator))


def _exact(value):
    mantissa, exponent = value.man_exp()
    return Fraction(int(mantissa)) * Fraction(2)**int(exponent)


def _pair_roots(a, b, c):
    """Return rational enclosures of the roots of a*z^2 + b*z + c."""
    if not a:
        return [(-c/b, -c/b)] if b else []
    discriminant = b*b - 4*a*c
    if discriminant < 0:
        return []
    numerator = isqrt(discriminant.numerator)
    denominator = isqrt(discriminant.denominator)
    if (numerator*numerator == discriminant.numerator
            and denominator*denominator == discriminant.denominator):
        root = Fraction(numerator, denominator)
        return [((s*root-b)/(2*a), (s*root-b)/(2*a)) for s in (-1, 1)]

    # Compute the larger numerator by adding magnitudes. Vieta's identity
    # then gives the other root without subtraction of nearby quantities.
    radical = _number(discriminant).sqrt()
    q = -(_number(b) + (radical if b >= 0 else -radical))/2
    roots = (q/_number(a), _number(c)/q)
    return [(_exact(x.lower()), _exact(x.upper())) for x in roots]


def _root_bands(scores):
    brackets = []
    for lhs, rhs in combinations(scores, 2):
        brackets.extend(_pair_roots(*(x-y for x, y in zip(lhs, rhs))))
    bands = []
    for lo, hi in sorted(brackets):
        if bands and lo <= bands[-1][1]:
            old_lo, old_hi = bands[-1]
            bands[-1] = old_lo, max(old_hi, hi)
        else:
            bands.append((lo, hi))
    return bands


def _value(coefficients, z):
    a, b, c = coefficients
    return (a*z+b)*z+c


@lru_cache(maxsize=16384)
def _quadratic_envelope_bound(scores, precision):
    with ctx.workprec(precision):
        sqrt2 = arb(2).sqrt()
        density_zero = 1/(2*arb.pi()).sqrt()
        arb_scores = tuple(tuple(map(_number, score)) for score in scores)

        @lru_cache(maxsize=None)
        def boundary(endpoint):
            if endpoint is None:
                return arb(0), arb(0), arb(0)
            z = _number(endpoint)
            density = density_zero*(-z*z/2).exp()
            return (abs(z)/sqrt2).erfc()/2, density, z*density

        def moments(left, right):
            ltail, lpdf, lweighted = boundary(left)
            rtail, rpdf, rweighted = boundary(right)
            if right is not None and right <= 0:
                mass = rtail - ltail
            elif left is not None and left >= 0:
                mass = ltail - rtail
            else:
                mass = 1 - ltail - rtail
            return mass, lpdf-rpdf, mass+lweighted-rweighted

        def one_winner(left, right):
            if left is None:
                sample = right - 1 if right is not None else Fraction(0)
            elif right is None:
                sample = left + 1
            else:
                sample = (left + right)/2
            winner = max(range(3), key=lambda i: _value(scores[i], sample))
            a, b, c = arb_scores[winner]
            mass, first, second = moments(left, right)
            return a*second + b*first + c*mass

        integral = arb(0)
        previous = None
        for lo, hi in _root_bands(scores):
            integral += one_winner(previous, lo)
            if lo < hi:
                domain = _number(lo).union(_number(hi))
                values = [_value(score, domain) for score in arb_scores]
                max_lo = max(v.lower() for v in values)
                max_hi = max(v.upper() for v in values)
                integral += max_lo.union(max_hi)*moments(lo, hi)[0]
            previous = hi
        return integral + one_winner(previous, None)


def quadratic_envelope_bound(scores, *, precision=128):
    """Enclose E[max_i (lambda_i Z^2 + mu_i Z + beta_i)] for standard normal Z.

    Each input row is an exact rational triple (lambda_i, mu_i, beta_i).
    The integral uses a single exact winner between isolated crossings and
    range enclosures within any nonzero-width crossing brackets.
    """
    coefficients = tuple(sorted(tuple(map(Fraction, row)) for row in scores))
    if len(coefficients) != 3 or any(len(row) != 3 for row in coefficients):
        raise ValueError("Exactly three rational coefficient triples are required")
    return _quadratic_envelope_bound(coefficients, precision)
