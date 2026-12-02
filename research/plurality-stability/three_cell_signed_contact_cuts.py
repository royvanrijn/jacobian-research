"""Directed moment cuts for a planar right simplex contact at rho=3/4.

Endpoints must enclose the advertised moments. A returned violation excludes
the entire box. An empty result only means these necessary cuts pass.
Rational arithmetic evaluates the cuts. Arb supplies the simplex constants
and accepts arbitrary exact rational anchors certified by the caller.
"""

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache

from three_cell_contact_anchor_cuts import degree_cut


RHO = Fraction(3, 4)
FIRST_WEIGHT_LOWER = Fraction(2473, 10000)
FIRST_WEIGHT_UPPER = Fraction(3581, 10000)
PURITY_FLOOR = Fraction(61, 200)
RADIAL_SECOND_CAP = Fraction(216369, 1000000)
RADIAL_FOURTH_CAP = Fraction(152889, 1000000)
PI_LOWER = Fraction(314159, 100000)
LOCAL_REGRET_CUTOFF = Fraction(1, 2**362)


def interval(value):
    """Return exact rational endpoints of a scalar, endpoint pair or Arb ball."""
    if hasattr(value, "fmpq"):
        low, high = value.lower(), value.upper()
        return Fraction(str(low.fmpq())), Fraction(str(high.fmpq()))
    if isinstance(value, (tuple, list)):
        low, high = map(Fraction, value)
        if low > high:
            raise ValueError(f"reversed interval {(low, high)}")
        return low, high
    value = Fraction(value)
    return value, value


def in_certified_local_radius(regret):
    """Test the aligned R1 cutoff of the explicit local signed comparison."""
    return interval(regret)[1] <= LOCAL_REGRET_CUTOFF


def square(value):
    """Enclose the square without assuming the interval has fixed sign."""
    low, high = interval(value)
    if low <= 0 <= high:
        return Fraction(0), max(low**2, high**2)
    return tuple(sorted((low**2, high**2)))


def weight(coordinates):
    """Enclose the squared norm in an orthonormal Gaussian Hermite basis."""
    endpoints = [square(value) for value in coordinates]
    return tuple(map(sum, zip(*endpoints))) if endpoints else (Fraction(0),) * 2


def _combine(*terms):
    combined = {}
    for multiplier, row in terms:
        for variable, coefficient in row.items():
            combined[variable] = combined.get(variable, 0) + multiplier * coefficient
    return {name: coefficient for name, coefficient in combined.items() if coefficient}


def _enclose_affine(coefficients, values, constant=Fraction(0)):
    lower = upper = constant
    for name, coefficient in coefficients.items():
        low, high = values[name]
        if coefficient < 0:
            low, high = high, low
        lower += coefficient * low
        upper += coefficient * high
    return lower, upper


@dataclass(frozen=True)
class AffineCut:
    """The affine expression must be nonnegative, or positive if strict."""

    name: str
    coefficients: dict
    strict: bool = False
    constant: Fraction = Fraction(0)

    def enclose(self, values):
        """Keep intervals shared across combined terms until this evaluation."""
        return _enclose_affine(self.coefficients, values, self.constant)

    def violated(self, values):
        upper = self.enclose(values)[1]
        return upper < 0 or (self.strict and upper == 0)


def _anchor_flags(anchors):
    """Sort anchors as (correlation, strict), defaulting to sound weak tests."""
    if hasattr(anchors, "items"):
        anchors = anchors.items()
    flags = {}
    for anchor in anchors:
        if isinstance(anchor, (tuple, list)):
            a, strict = anchor
            flags[Fraction(a)] = bool(strict)
        else:
            flags[Fraction(anchor)] = False
    return tuple(sorted(flags.items()))


def _maximum_slope_mass(correlation, first_degree):
    """Return the exact maximum of m*r**m over integers m>=first_degree."""
    degree = first_degree
    while correlation * (degree + 1) > degree:
        degree += 1
    return degree * correlation**degree


@lru_cache(maxsize=32)
def _spectral_rows(correlation, first_degree, flags, last_chord):
    r, p = correlation, first_degree
    if not (0 < r < 1 and 1 <= p <= last_chord):
        raise ValueError("use 0 < r < 1 and 1 <= first degree <= last chord")
    if any(not (0 < a < 1 and a != r) for a, _ in flags):
        raise ValueError("each anchor must lie in (0,1) and differ from r")
    rows = [
        AffineCut("parseval_mass", {"P": Fraction(1)}),
        AffineCut("residual_energy", {"B": Fraction(1)}),
        AffineCut("residual_energy_cap", {"P": r**p, "B": Fraction(-1)}),
        AffineCut("residual_slope_floor", {"C": Fraction(1), "B": Fraction(-p)}),
    ]
    lower_h = [("first_tail_degree", {"B": Fraction(p)}, False)]
    upper_h = [
        ("slope_budget", {"C": Fraction(1)}, False),
        ("parseval_slope", {"P": _maximum_slope_mass(r, p)}, False),
    ]
    for degree in range(p, last_chord + 1):
        intercept, slope = degree_cut(r, 1, degree)
        upper_h.append((f"parseval_{degree}", {"P": 1/slope, "B": -intercept/slope}, False))
        for anchor, strict in flags:
            intercept, slope = degree_cut(r, anchor, degree)
            bound = (f"anchor_{anchor}_{degree}", {anchor: 1/slope, "B": -intercept/slope}, strict)
            if slope < 0:
                lower_h.append(bound)
            else:
                upper_h.append(bound)
    for lower_name, lower, lower_strict in lower_h:
        for upper_name, upper, upper_strict in upper_h:
            row = _combine((1, upper), (-1, lower))
            rows.append(AffineCut(f"{lower_name}_vs_{upper_name}", row, lower_strict or upper_strict))
    return tuple(rows)


def spectral_rows(correlation, first_degree, anchors=(), *, last_chord=9):
    """Project the common slope variable from selected AC5 chord inequalities.

    Row variables P, B, C denote residual Parseval, target energy and scaled
    slope cap. An anchor a is the Fraction variable for its residual budget.
    An anchor may be a rational number or (rational number, strictness).
    Anchors need an independently proven simplex comparison.
    """
    return _spectral_rows(Fraction(correlation), first_degree, _anchor_flags(anchors), last_chord)


def _violation_names(rows, values):
    return tuple(row.name for row in rows if row.violated(values))


def _expand_rows(rows, variables):
    return tuple(
        AffineCut(
            row.name,
            _combine(*((coefficient, variables[name]) for name, coefficient in row.coefficients.items())),
            row.strict,
            row.constant,
        )
        for row in rows
    )


def _residual_variables(correlation, head_length, anchors, prefix, mass, stability, slope, factor):
    def head(base, degree_factor):
        return {
            (prefix, m): -base**m * degree_factor(m) for m in range(1, head_length + 1)
        }

    variables = {
        "P": {mass: factor, **head(Fraction(1), lambda m: 1)},
        "B": {stability: factor, **head(correlation, lambda m: 1)},
        "C": {slope: factor, **head(correlation, lambda m: m)},
    }
    for a, _ in anchors:
        variables[a] = {("anchor_loss", a): factor, **head(a, lambda m: 1)}
    return variables


@lru_cache(maxsize=32)
def _contact_rows(head_length, anchors, last_chord):
    if head_length < 2:
        raise ValueError("the signed comparison needs at least degrees one and two")
    variables = _residual_variables(
        RHO, head_length, anchors, "transfer_weight", "mismatch", "score_loss",
        "scaled_slope", Fraction(2),
    )
    rows = _expand_rows(spectral_rows(RHO, head_length+1, anchors, last_chord=last_chord), variables)
    return (
        AffineCut("signed_degree_two", {
            ("transfer_weight", 1): Fraction(1, 2), ("transfer_weight", 2): Fraction(3, 16),
            "score_loss": Fraction(-2), "scaled_slope": Fraction(2, 3),
        }, True),
        *rows,
    )


def contact_rows(head_length, anchors=(), *, last_chord=9):
    """Return exact affine cuts in the primitive transfer features.

    A row means constant + sum(coefficient*feature) >= 0, strictly when
    specified. Features are mismatch, score_loss, scaled_slope and the
    tuples ("transfer_weight", m) or ("anchor_loss", a).
    """
    return _contact_rows(head_length, _anchor_flags(anchors), last_chord)


def contact_cut_reasons(
    mismatch, score_loss, scaled_slope, transfer_weights, anchors=None, *,
    strict_anchors=(), first_weight=None, circular_mixing=None, circular_impurity=None,
    radial_weight=None, second_weight=None, last_chord=9,
):
    """Test the transfer of a nonsimplex right contact against the same simplex.

    Transfer weights are W_m(1_A-1_T), in increasing degree. Scaled slope
    means r*L'_r, not D'_r or S'_r. Anchors map a to the enclosure of L_a.
    The optional unshifted moments belong to the candidate A.
    """
    anchors = {} if anchors is None else {Fraction(a): value for a, value in anchors.items()}
    strict = {Fraction(a) for a in strict_anchors}
    flags = {a: a in strict for a in anchors}
    values = {
        "mismatch": interval(mismatch), "score_loss": interval(score_loss),
        "scaled_slope": interval(scaled_slope),
    }
    values.update({("transfer_weight", m): interval(value) for m, value in enumerate(transfer_weights, 1)})
    values.update({("anchor_loss", a): interval(value) for a, value in anchors.items()})
    return _violation_names(contact_rows(len(transfer_weights), flags, last_chord=last_chord), values) + purity_cut_reasons(
        first_weight, circular_mixing, circular_impurity, radial_weight=radial_weight,
        second_weight=second_weight,
    )


@lru_cache(maxsize=32)
def simplex_values(correlation):
    """Return exact rational enclosures for S_r(T) and r*S'_r(T)."""
    from flint import arb, ctx

    correlation = Fraction(correlation)
    with ctx.workprec(120):
        r = arb(correlation.numerator) / correlation.denominator
        pi = arb.pi()
        upper_angle = (-r).acos()
        lower_angle = (r/2).acos()
        stability = arb(1)/3 + 3*(upper_angle**2-lower_angle**2)/(4*pi**2)
        scaled_slope = 3*r/(2*pi**2) * (
            upper_angle/(1-r**2).sqrt() + lower_angle/(2*(1-r**2/4).sqrt())
        )
        return interval(stability), interval(scaled_slope)


@lru_cache(maxsize=64)
def _simplex_higher_value(correlation):
    """Enclose (u*d/du)^2 S_u(T) using the second derivative of (D0)."""
    from flint import arb, ctx

    with ctx.workprec(120):
        u = arb(correlation.numerator) / correlation.denominator
        a, b = (-u).acos(), (u/2).acos()
        alpha, beta = (1-u**2).sqrt(), (1-u**2/4).sqrt()
        derivative = a/alpha + b/(2*beta)
        second_derivative = 1/alpha**2 + a*u/alpha**3 - 1/(4*beta**2) + b*u/(8*beta**3)
        return interval(3*u/(2*arb.pi()**2) * (derivative+u*second_derivative))


def _projection_laws(correlation, derivative_order):
    if correlation == 1 and derivative_order == 0:
        return interval(Fraction(2, 3))
    if derivative_order == 2:
        return _simplex_higher_value(correlation)
    value = simplex_values(correlation)[derivative_order]
    return tuple(x-Fraction(1, 3) for x in value) if derivative_order == 0 else value


@lru_cache(maxsize=32)
def _gram_values(axes, simplex_head_weights):
    return tuple(tuple(
        _enclose_affine(
            {m: -m**(order+other_order)*(scale*other_scale)**m for m, _ in simplex_head_weights},
            dict(simplex_head_weights),
            endpoint,
        )[index]
        for index, endpoint in enumerate(
            _projection_laws(scale*other_scale, order+other_order)
        )
    ) for scale, order in axes for other_scale, other_order in axes)


def _small_directions(size):
    for i in range(size):
        yield tuple(int(j == i) for j in range(size))
        for k in range(i):
            yield tuple(int(j == i) + int(j == k) for j in range(size))
            yield tuple(int(j == i) - int(j == k) for j in range(size))


def overlap_cut_reasons(
    mismatch, score_loss, scaled_slope, transfer_weights, head_overlaps,
    simplex_head_weights, anchors=None, *, directions=None,
):
    """Cut impossible joint regret data using the tail Gram form of AC5.

    Head overlaps are <Pi_m(1_A-1_T), Pi_m 1_T> for m>=1, summed over labels.
    Simplex head weights are ||Pi_m 1_T||^2. All sequences use the same head.
    Direction entries correspond to mismatch, L_r, r*L'_r, then increasing
    anchor correlations. Every direction is merely a witness search choice.
    The returned exclusion validates its Cauchy--Schwarz inequality exactly.
    """
    if not (len(transfer_weights) == len(head_overlaps) == len(simplex_head_weights)):
        raise ValueError("the transfer, overlap and simplex heads must have the same size")
    anchors = {} if anchors is None else {Fraction(a): value for a, value in anchors.items()}
    ordered = tuple(sorted(anchors))
    axes = ((Fraction(1), 0), (RHO, 0), (RHO, 1), *((a, 0) for a in ordered))
    goal_costs = (mismatch, score_loss, scaled_slope, *(anchors[a] for a in ordered))
    weights = tuple((m, interval(value)) for m, value in enumerate(simplex_head_weights, 1))
    gram = _gram_values(axes, weights)
    values = {("cost", j): interval(cost) for j, cost in enumerate(goal_costs)}
    values.update({("overlap", m): interval(value) for m, value in enumerate(head_overlaps, 1)})
    tail_mass_upper = 2*interval(mismatch)[1] - sum(interval(w)[0] for w in transfer_weights)
    size = len(axes)
    for direction in _small_directions(size) if directions is None else directions:
        direction = tuple(map(Fraction, direction))
        if len(direction) != size:
            raise ValueError("direction size does not match the Gram axes")
        coefficients = {("cost", j): d for j, d in enumerate(direction) if d}
        coefficients.update({
            ("overlap", m): sum(d * m**order * scale**m for d, (scale, order) in zip(direction, axes))
            for m, _ in weights
        })
        score_square_lower = square(_enclose_affine(coefficients, values))[0]
        if score_square_lower == 0:
            continue
        gram_upper = sum(
            product * endpoints[1 if product > 0 else 0]
            for product, endpoints in zip((d * e for d in direction for e in direction), gram, strict=True)
        )
        if score_square_lower > tail_mass_upper * max(0, gram_upper):
            return ("joint_simplex_tail_gram",)
    return ()


@lru_cache(maxsize=32)
def _stability_rows(head_length, flags, last_chord):
    variables = _residual_variables(
        RHO, head_length, flags, "candidate_weight", "candidate_mass",
        "target_energy", "target_slope", Fraction(1),
    )
    return _expand_rows(spectral_rows(RHO, head_length+1, flags, last_chord=last_chord), variables)


def stability_cut_reasons(
    candidate_weights, anchor_correlations=(), *, last_chord=9, target=None,
):
    """Test actual W_m(A) against exact Parseval, the tie and its slope.

    By default the target value and scaled slope are the directed simplex
    enclosures. An explicit target is (S_r(T), r*S'_r(T)) with each entry
    enclosing the stated feature. It is also useful for arithmetic fixtures.
    """
    if not candidate_weights:
        raise ValueError("at least the first candidate moment is required")
    s, slope = simplex_values(RHO) if target is None else map(interval, target)
    flags = _anchor_flags(anchor_correlations)
    values = {
        "candidate_mass": interval(Fraction(2, 3)),
        "target_energy": tuple(x-Fraction(1, 3) for x in s),
        "target_slope": slope,
    }
    values.update({("candidate_weight", m): interval(value) for m, value in enumerate(candidate_weights, 1)})
    for a, _ in flags:
        values[("anchor_loss", a)] = tuple(x-Fraction(1, 3) for x in simplex_values(a)[0])
    rows = _stability_rows(len(candidate_weights), flags, last_chord)
    return _violation_names(rows, values) + purity_cut_reasons(candidate_weights[0])


def purity_cut_reasons(
    first_weight=None, circular_mixing=None, circular_impurity=None, *,
    radial_weight=None, second_weight=None,
):
    """Apply SC5 and radial/total Parseval inequalities for an actual right tie.

    An omitted circular statistic is relaxed over its full physical range.
    If provided, radial_weight is the angular-mean projection of W_2(A).
    """
    two_thirds = Fraction(2, 3)
    one = Fraction(1)
    first_low, first_up = interval(first_weight if first_weight is not None else (Fraction(0), one))
    mixing_low, mixing_up = interval(circular_mixing if circular_mixing is not None else (Fraction(0), two_thirds))
    impurity_low, impurity_up = interval(circular_impurity if circular_impurity is not None else (Fraction(0), two_thirds))
    radial_low, radial_up = interval(radial_weight if radial_weight is not None else (Fraction(0), RADIAL_SECOND_CAP))
    second_low, second_up = interval(second_weight if second_weight is not None else (radial_low, two_thirds))
    reasons = []
    if first_up <= FIRST_WEIGHT_LOWER:
        reasons.append("right_contact_first_weight")
    if first_low > FIRST_WEIGHT_UPPER:
        reasons.append("maximal_first_weight")
    if mixing_up <= PURITY_FLOOR:
        reasons.append("right_contact_circular_mixing")
    if impurity_up <= PURITY_FLOOR:
        reasons.append("right_contact_circular_impurity")
    first_low = max(FIRST_WEIGHT_LOWER, first_low)
    first_up = min(FIRST_WEIGHT_UPPER, first_up)
    radial_low = max(Fraction(0), radial_low)
    radial_up = min(RADIAL_SECOND_CAP, radial_up, second_up)
    if radial_low > radial_up or first_low + second_low > two_thirds:
        reasons.append("circular_parseval")
    impurity_low = max(PURITY_FLOOR, impurity_low)
    impurity_up = min(two_thirds, impurity_up)
    if impurity_up < impurity_low:
        reasons.append("circular_impurity_range")
        return tuple(reasons)
    # M >= E, M <= 2E - 3E²/2, and all nonradial Hermite mass is M.
    mixing_low = max(
        PURITY_FLOOR, mixing_low, impurity_low, PI_LOWER**2*first_low/8,
        first_low + max(Fraction(0), second_low-radial_up),
    )
    mixing_up = min(mixing_up, two_thirds, two_thirds-radial_low, 2*impurity_up-3*impurity_up**2/2)
    if mixing_low > mixing_up:
        reasons.append("joint_circular_parseval")
    r = RHO
    base = Fraction(1, 3) + two_thirds*r**6 + (r**2-r**6)*radial_up + (r**4-r**6)*RADIAL_FOURTH_CAP
    stability_upper = base + (r**2-r**6)*mixing_up + (r-r**2)*first_up
    if stability_upper < Fraction(67098608, 100000000):
        reasons.append("radial_stability_tail")
    return tuple(reasons)
