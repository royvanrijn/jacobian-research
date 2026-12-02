"""Exact integer-anchor screening for the transfer spectrum at a right contact."""

from fractions import Fraction


def residual_from_contact(correlation, mismatch, score_loss, scaled_slope, head=()):
    """Return residual Parseval mass, contact energy, and upper slope budget.

    The head is a sequence of W_m(e) for degrees m=1,2,... .
    The scaled slope is r*L'_r, and mismatch is the changed-label mass.
    """
    r = Fraction(correlation)
    weights = tuple(map(Fraction, head))
    weighted = [r**m*w for m,w in enumerate(weights,1)]
    return (2*Fraction(mismatch)-sum(weights),
            2*Fraction(score_loss)-sum(weighted),
            2*Fraction(scaled_slope)-sum(m*w for m,w in enumerate(weighted,1)))


def anchor_budget(anchor, score_loss, head=()):
    """Return the residual upper budget 2 L_a - sum_{m<=head} a^m W_m(e)."""
    a = Fraction(anchor)
    return 2*Fraction(score_loss)-sum(a**m*Fraction(w) for m,w in enumerate(head,1))


def degree_cut(correlation, anchor, degree):
    """Return the coefficients of B,H in an integer mean cut."""
    t = Fraction(anchor)/Fraction(correlation)
    slope = t**degree*(t-1)
    return t**degree-degree*slope, slope


def parseval_cut(correlation, anchor, degree):
    """Return the coefficients of P,B in a lower-anchor Parseval cut."""
    r, a = Fraction(correlation), Fraction(anchor)
    assert 0 < a < r < 1
    slope = (a**(degree+1)-a**degree)/(r**(degree+1)-r**degree)
    return a**degree-slope*r**degree, slope


def bracket_decreasing_power(base, value, first_degree):
    """Find k with base**k >= value > base**(k+1)."""
    assert 0 < base < 1 and 0 < value <= base**first_degree
    left, right = first_degree, first_degree+1
    while base**right >= value:
        left, right = right, 2*right
    while right-left > 1:
        middle = (right+left)//2
        if base**middle >= value:
            left = middle
        else:
            right = middle
    return left


def crossing(base, value, first_degree):
    """Invert the polygon through (m, base**m) at a feasible value."""
    if base < 1:
        degree = bracket_decreasing_power(base, value, first_degree)
    else:
        degree = bracket_decreasing_power(1/base, 1/value, first_degree)
    return degree+(value-base**degree)/(base**(degree+1)-base**degree)


def necessary_mean_window(correlation, residual, anchors, *, first_degree=3):
    """Screen a fixed finite set of rational anchor budgets.

    Each anchor is (a, residual_upper_budget, strict). The returned
    window is (lo, hi, lo_is_open, hi_is_open). None certifies
    infeasibility. The tuple () denotes an admissible zero tail, whose
    mean is undefined. With strict budgets at every anchor, a
    nonempty window is equivalent to feasibility of the abstract
    tail spectrum. With weak budgets a boundary can represent only
    a limiting spectrum.

    The anchor inequalities are necessary conditions for an ordinary
    right contact. Feasibility here concerns nonnegative modal weights;
    actual transfer geometry imposes additional conditions.
    """
    r = Fraction(correlation)
    p = int(first_degree)
    assert 0 < r < 1 and p == first_degree and p >= 1
    P, B, C = map(Fraction, residual)
    anchors = [(Fraction(a), Fraction(cap), strict) for a,cap,strict in anchors]
    assert all(0<a<1 and a!=r for a,_,_ in anchors)

    if P < 0 or B < 0 or C < 0:
        return None
    if P == 0:
        if B != 0 or any(cap < 0 or (strict and cap == 0) for _,cap,strict in anchors):
            return None
        return ()
    if B == 0 or B > P*r**p:
        return None

    lo = Fraction(p)
    hi = min(C/B, crossing(1/r, P/B, p))
    lo_open = B < P*r**p
    hi_open = False

    for a, cap, strict in anchors:
        t, value = a/r, cap/B
        edge = t**p
        if t < 1:
            if value <= 0:
                return None
            if value > edge:
                continue
            bound = crossing(t, value, p)
            if bound > lo:
                lo, lo_open = bound, strict
            elif bound == lo:
                lo_open = lo_open or strict
        else:
            if value < edge or (value == edge and strict):
                return None
            bound = crossing(t, value, p)
            if bound < hi:
                hi, hi_open = bound, strict
            elif bound == hi:
                hi_open = hi_open or strict

    if hi < lo or (hi == lo and (lo_open or hi_open)):
        return None
    return lo, hi, lo_open, hi_open
