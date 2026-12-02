"""Directed inner support bounds for the three-cell signed-contact solver.

The grid partitions a disk into exact polar cells contained in the reference
simplex sectors. Each feature ball encloses its full range on the cell. The
core integral of the pointwise minimum uses a lower endpoint on each cell.
A separate Gaussian estimate covers the entire complement of the disk.
The midpoint arrays help choose dual multipliers but provide no proof.
"""

from fractions import Fraction
from itertools import product

from flint import acb, arb


TARGET_R = Fraction(3, 4)
DEFAULT_ANCHOR = Fraction(1731, 2500)
MOMENT_COUNT = 15
MISMATCH = 15
SIGNED_LOSS = 16
LOSS = 17
SCALED_SLOPE = 18
ANCHOR_START = 19
HERMITE_NAMES = ("x", "y", "xx", "xy", "yy")


def as_ball(value):
    """Enclose a rational, Arb ball, or exact binary floating-point value."""
    if isinstance(value, Fraction):
        return arb(value.numerator) / value.denominator
    if isinstance(value, arb):
        return value
    if isinstance(value, float):
        numerator, denominator = value.as_integer_ratio()
        return arb(numerator) / denominator
    return arb(value)


def interval(lower, upper):
    lower, upper = as_ball(lower), as_ball(upper)
    if lower.lower() > upper.upper():
        raise ValueError("Reversed interval endpoints")
    return lower.union(upper)


def clamp(value, bounds):
    return value.intersection(bounds) if value.is_finite() else bounds


def square(value):
    # Arb generic powers can return an indeterminate interval for a ball
    # crossing zero. Squared endpoint magnitudes give the exact range hull.
    lo, hi = value.lower(), value.upper()
    minimum = min_abs(value)
    maximum = max(abs(lo), abs(hi)).upper()
    return (minimum * minimum).union(maximum * maximum)


def normal_cdf(value):
    return clamp((1 + (value / arb(2).sqrt()).erf()) / 2, interval(0, 1))


def normal_pdf(value):
    return clamp((-square(value) / 2).exp(), interval(0, 1)) / (2 * arb.pi()).sqrt()


def normal_bivariate_center(u, v):
    """Directed CDF at the fixed correlation 1/2 by Plackett integration."""
    u, v = u.mid(), v.mid()
    two_pi = 2 * arb.pi()

    def density(t, analytic):
        variance = 1 - t**2
        exponent = (-u**2 + 2 * t * u * v - v**2) / (2 * variance)
        return exponent.exp() / (two_pi * variance.sqrt(analytic=analytic))

    extra = acb.integral(
        density, 0, arb(1) / 2, rel_tol=arb("1e-20"), abs_tol=arb("1e-20")
    ).real
    if not extra.is_finite():
        raise ArithmeticError("Bivariate CDF integration did not enclose a value")
    return normal_cdf(u) * normal_cdf(v) + extra


def normal_bivariate_derivatives(u, v):
    sigma = arb(3).sqrt() / 2
    return (
        normal_pdf(u) * normal_cdf((v - u / 2) / sigma),
        normal_pdf(v) * normal_cdf((u - v / 2) / sigma),
    )


def simplex_normals():
    """Normals for all three sectors with label zero pointing right."""
    root_three = arb(3).sqrt()
    axes = (
        (arb(1), arb(0)),
        (-arb(1) / 2, root_three / 2),
        (-arb(1) / 2, -root_three / 2),
    )
    normals = tuple(
        tuple(((x - X) / root_three, (y - Y) / root_three)
              for j, (X, Y) in enumerate(axes) if i != j)
        for i, (x, y) in enumerate(axes)
    )
    return axes, normals


def simplex_moments():
    """Exact (enclosed) unweighted Hermite moments of the reference labels."""
    axes, _ = simplex_normals()
    first = arb(3).sqrt() / (2 * (2 * arb.pi()).sqrt())
    second = arb(3).sqrt() / (4 * arb.pi())
    return tuple(
        (
            first * x,
            first * y,
            second * (x**2 - y**2) / arb(2).sqrt(),
            second * 2 * x * y,
            -second * (x**2 - y**2) / arb(2).sqrt(),
        )
        for x, y in axes
    )


def hermites(x, y):
    root_two = arb(2).sqrt()
    return x, y, (square(x) - 1) / root_two, x * y, (square(y) - 1) / root_two


def simplex_scores(x, y, mean_x, mean_y, normals, correlation, with_slope=False):
    """Enclose the value range and cell average of each simplex score."""
    r = as_ball(correlation)
    variance = 1 - r**2
    scale = r / variance.sqrt()
    scores, slopes, mean_scores, mean_slopes = [], [], [], []
    for (a, b), (c, d) in normals:
        u, v = scale * (a * x + b * y), scale * (c * x + d * y)
        u0, v0 = scale * (a * mean_x + b * mean_y), scale * (c * mean_x + d * mean_y)
        du, dv = normal_bivariate_derivatives(u, v)
        du0, dv0 = normal_bivariate_derivatives(u0, v0)
        center = normal_bivariate_center(u0, v0)
        center += (u0 - u0.mid()) * du0 + (v0 - v0.mid()) * dv0
        scores.append(clamp(center + (u - u0) * du + (v - v0) * dv, interval(0, 1)))
        # The linear part at the exact cell mean integrates to zero.
        mean_scores.append(clamp(
            center + (u - u0) * (du - du0) + (v - v0) * (dv - dv0), scores[-1]
        ))
        if with_slope:
            first, second = scaled_slope_gradient(u, v, du, dv, variance)
            first0, second0 = scaled_slope_gradient(u0, v0, du0, dv0, variance)
            slope_bound = 2 * normal_pdf(arb(1)) / variance
            slopes.append(clamp((u * du + v * dv) / variance, interval(-slope_bound, slope_bound)))
            mean_slopes.append(clamp(
                (u0 * du0 + v0 * dv0) / variance
                + (u - u0) * (first - first0) + (v - v0) * (second - second0), slopes[-1]
            ))
    return tuple(scores), tuple(slopes), tuple(mean_scores), tuple(mean_slopes)


def scaled_slope_gradient(u, v, du, dv, variance):
    sigma = arb(3).sqrt() / 2
    uv = normal_pdf(u) * normal_pdf((v - u / 2) / sigma) / sigma
    uu, vv = -u * du - uv / 2, -v * dv - uv / 2
    return (du + u * uu + v * uv) / variance, (dv + u * uv + v * vv) / variance


def radial_statistics(left, right):
    left2, right2 = left**2 / 2, right**2 / 2
    at_left, at_right = (-left2).exp(), (-right2).exp()
    mass = at_left - at_right
    mean = arb(2).sqrt() * (left2.gamma_upper(arb(3) / 2) - right2.gamma_upper(arb(3) / 2)) / mass
    mean2 = 2 * ((left2 + 1) * at_left - (right2 + 1) * at_right) / mass
    return mass, mean, mean2


def polar_hermite_means(theta_left, theta_right, radial_mean, radial_mean2):
    width = theta_right - theta_left
    cos_theta = (theta_right.sin() - theta_left.sin()) / width
    sin_theta = (theta_left.cos() - theta_right.cos()) / width
    cos_double = ((2 * theta_right).sin() - (2 * theta_left).sin()) / (2 * width)
    sin_double = ((2 * theta_left).cos() - (2 * theta_right).cos()) / (2 * width)
    return (
        radial_mean * cos_theta,
        radial_mean * sin_theta,
        (radial_mean2 * (1 + cos_double) / 2 - 1) / arb(2).sqrt(),
        radial_mean2 * sin_double / 2,
        (radial_mean2 * (1 - cos_double) / 2 - 1) / arb(2).sqrt(),
    )


def clip_nonnegative(value, maximum):
    """Enclose a known nonnegative real below the supplied maximum."""
    return interval(max(arb(0), value.lower()), min(maximum.upper(), max(arb(0), value.upper())))


def hermite_tail_envelopes(cutoff):
    """L1 tail envelopes for each raw Hermite outside the cutoff disk."""
    argument = as_ball(cutoff)**2 / 2
    tail = (-argument).exp()
    first = arb(2).sqrt() * argument.gamma_upper(arb(3) / 2)
    second = 2 * (argument + 1) * tail
    return tail, (first, first, (second + tail) / arb(2).sqrt(),
                  second / 2, (second + tail) / arb(2).sqrt())


def fraction_rectangle(x, y, bits=40):
    """Directed dyadic rectangle containing the Arb coordinate box."""
    scale = 2**bits
    return tuple(
        Fraction(int(endpoint.unique_fmpz()), scale)
        for value in (x, y)
        for endpoint in ((scale * value.lower()).floor(), (scale * value.upper()).ceil())
    )


class AssignmentGrid:
    """A directed support evaluator for balanced, possibly fractional labels.

    Each feature at index 0 through 14 is an absolute Hermite moment in
    label-major order, with normalized Hermites x, y, (x^2-1)/sqrt(2),
    xy, (y^2-1)/sqrt(2). These are moments of A, not of A minus T.
    Indices 15 through 18 are mismatch, L_K, L_r, and r L'_r.
    Index 19 onward records L_a in the input anchor order.
    """

    def __init__(self, radial_panels=16, angular_panels=12, cutoff=5,
                 anchors=(DEFAULT_ANCHOR,), correlation=TARGET_R):
        if radial_panels < 1 or angular_panels < 1 or Fraction(cutoff) <= 0:
            raise ValueError("The polar grid requires positive dimensions and cutoff")
        if Fraction(correlation) != TARGET_R:
            raise ValueError("The signed nonnegativity tail bound requires r=3/4")
        self.anchors = tuple(Fraction(anchor) for anchor in anchors)
        if any(not 0 < anchor < 1 for anchor in self.anchors):
            raise ValueError("An anchor correlation must lie strictly between zero and one")
        self.r = as_ball(correlation)
        self.cutoff = Fraction(cutoff)
        self.radial_panels = radial_panels
        self.angular_panels = angular_panels
        self.reference_moments = simplex_moments()
        self.feature_names = tuple(
            f"label{i}_{name}" for i, name in product(range(3), HERMITE_NAMES)
        ) + ("mismatch", "signed_loss", "loss", "scaled_slope") + tuple(
            f"loss_at_{anchor}" for anchor in self.anchors
        )
        self.tail_mass, self.tail_hermites = hermite_tail_envelopes(self.cutoff)
        radial_edges = [
            as_ball(self.cutoff * index / self.radial_panels)
            for index in range(self.radial_panels + 1)
        ]
        self.radial_weights = tuple(
            (-left**2 / 2).exp() - (-right**2 / 2).exp()
            for left, right in zip(radial_edges, radial_edges[1:])
        )
        self.tail_slope = 4 / ((1 - self.r**2) * (2 * arb.pi() * arb(1).exp()).sqrt())
        self.boxes, self.weights, self.features, self.mean_features, self.winner_tails = self._evaluate_cells()

    def _label_features(self, sector, h, scores, slopes, anchors, signed_floors):
        zero = arb(0)
        rows = []
        for label in range(3):
            row = [zero] * MOMENT_COUNT
            row[5 * label:5 * label + 5] = h
            if label == sector:
                row.extend([zero] * (4 + len(self.anchors)))
            else:
                loss = scores[sector] - scores[label]
                slope = slopes[sector] - slopes[label]
                signed = clip_nonnegative(loss - slope / 3, 1 + self.tail_slope / 3)
                # The wider-strip proof gives Kgap >= min(t,1)/41.
                signed = interval(max(signed.lower(), signed_floors[label]), signed.upper())
                row.extend((arb(1), signed, clip_nonnegative(loss, arb(1)), slope))
                row.extend(clip_nonnegative(score[sector] - score[label], arb(1)) for score in anchors)
            rows.append(tuple(row))
        return tuple(rows)

    def _evaluate_cells(self):
        axes, normals = simplex_normals()
        boxes, weights, feature_rows, mean_rows, winner_tails = [], [], [], [], []
        radial_edges = [
            as_ball(self.cutoff * index / self.radial_panels)
            for index in range(self.radial_panels + 1)
        ]
        radial = [radial_statistics(left, right) for left, right in zip(radial_edges, radial_edges[1:])]
        a = self.r**2
        scale = a / (1 + a)
        minimum_at = (((1 + a)**2 * (1 - a**2)).log()) / scale
        # The derivative of the omitted diagonal sum has minimum a²(2-t*)
        # at t*=minimum_at, where t is the squared polar radius.
        assert 0 < minimum_at and minimum_at < 2
        for sector in range(3):
            start = (2 * sector - 1) * arb.pi() / 3
            width = 2 * arb.pi() / (3 * self.angular_panels)
            for angular_index in range(self.angular_panels):
                theta_left, theta_right = start + angular_index * width, start + (angular_index + 1) * width
                theta = interval(theta_left, theta_right)
                cos_theta, sin_theta = theta.cos(), theta.sin()
                for radial_index, (mass, mean, mean2) in enumerate(radial):
                    left, right = radial_edges[radial_index:radial_index + 2]
                    radius = interval(left, right)
                    x, y = radius * cos_theta, radius * sin_theta
                    weight = mass / (3 * self.angular_panels)
                    h = hermites(x, y)
                    mean_h = polar_hermite_means(theta_left, theta_right, mean, mean2)
                    args = x, y, mean_h[0], mean_h[1], normals
                    scores, slopes, mean_scores, mean_slopes = simplex_scores(*args, self.r, with_slope=True)
                    anchor_pairs = [simplex_scores(*args, anchor) for anchor in self.anchors]
                    sx, sy = axes[sector]
                    floors = [min(arb(1), max(arb(0),
                              (((sx-lx)*x + (sy-ly)*y) / arb(3).sqrt()).lower())) / 41
                              for lx, ly in axes]
                    rows = self._label_features(sector, h, scores, slopes,
                                                [row[0] for row in anchor_pairs], floors)
                    averages = self._label_features(
                        sector, mean_h, mean_scores, mean_slopes, [row[2] for row in anchor_pairs], floors
                    )
                    t = right**2
                    diag = (scale * t).exp() / (1 - a**2)
                    retained = 1 + a * t + a**2 * (t**2 / 2 - t + 1)
                    winner_tail = (diag - retained).sqrt().upper()
                    boxes.append((x, y))
                    weights.append(weight)
                    feature_rows.append(rows)
                    mean_rows.append(averages)
                    winner_tails.append(winner_tail)
        return tuple(boxes), tuple(weights), tuple(feature_rows), tuple(mean_rows), tuple(winner_tails)

    @property
    def rectangles(self):
        """Directed dyadic bounding boxes in xmin,xmax,ymin,ymax order."""
        return tuple(fraction_rectangle(x, y) for x, y in self.boxes)

    def winner_mask(self, moment_lo, moment_hi, beta_lo, beta_hi):
        """Bit masks of labels still allowed by the actual winner equations.

        The inputs bound the raw absolute [3,5] moments and the three prices.
        The norm bound for the omitted pair contrast uses its exact L2 norm
        squared 2/3 and the retained pair coefficients.
        """
        moments = tuple(
            tuple(interval(lower, upper) for lower, upper in zip(row_lo, row_hi, strict=True))
            for row_lo, row_hi in zip(moment_lo, moment_hi, strict=True)
        )
        beta = tuple(interval(a, b) for a, b in zip(beta_lo, beta_hi, strict=True))
        if len(beta) != 3 or len(moments) != 3 or any(len(row) != 5 for row in moments):
            raise ValueError("Winner boxes require three prices and a 3 by 5 moment box")
        contrasts = {}
        for i, j in product(range(3), repeat=2):
            if i == j:
                continue
            coeff = tuple(x - y for x, y in zip(moments[i], moments[j], strict=True))
            norm = arb(2) / 3 - sum(min_abs(c)**2 for c in coeff)
            if norm.upper() < 0:
                return (0,) * len(self.weights)
            contrasts[i, j] = (
                tuple(self.r**(1 + (index >= 2)) * c for index, c in enumerate(coeff)),
                beta[i] - beta[j],
                max(arb(0), norm.upper()).sqrt().upper(),
            )
        masks = []
        for rows, tail in zip(self.features, self.winner_tails, strict=True):
            h = rows[0][:5]
            allowed = 0
            for i in range(3):
                possible = True
                for j in range(3):
                    if i == j:
                        continue
                    coeff, price, error = contrasts[i, j]
                    score = sum(c * h_i for c, h_i in zip(coeff, h, strict=True)) - price
                    if score.upper() + error * tail < 0:
                        possible = False
                        break
                if possible:
                    allowed |= 1 << i
            masks.append(allowed)
        return tuple(masks)

    def _tail_dual_lower(self, coefficients, prices):
        # The pointwise worst label can vary on the tail. Bound the raw
        # coefficient coordinate-wise before using its radial envelope.
        moment_penalty = sum(
            max(abs(coefficients[5 * label + k]).upper() for label in range(3)) * integral
            for k, integral in enumerate(self.tail_hermites)
        )
        positive_loss_penalty = sum(
            min(arb(0), coefficients[k].lower())
            for k in (MISMATCH, LOSS, *range(ANCHOR_START, len(coefficients)))
        )
        positive_loss_penalty += min(arb(0), coefficients[SIGNED_LOSS].lower()) * (1 + self.tail_slope / 3)
        slope_penalty = abs(coefficients[SCALED_SLOPE]).upper() * self.tail_slope
        price_floor = min(price.lower() for price in prices)
        return (price_floor + positive_loss_penalty - slope_penalty) * self.tail_mass - moment_penalty

    def dual_lower(self, coefficients, label_prices=None, allowed=None):
        """Certified lower bound on the linear functional of balanced labels.

        A bit set in allowed[cell] admits that label on the whole cell.
        Admissible labels may vary arbitrarily in each cell. The caller must
        ensure that no actual candidate is discarded by a supplied mask.
        """
        coeff = tuple(as_ball(value) for value in coefficients)
        prices = (arb(0),) * 3 if label_prices is None else tuple(map(as_ball, label_prices))
        if len(coeff) != len(self.feature_names) or len(prices) != 3:
            raise ValueError("Incorrect feature or price count")
        masks = (7,) * len(self.weights) if allowed is None else tuple(allowed)
        if len(masks) != len(self.weights) or any(mask not in range(8) for mask in masks):
            raise ValueError("Expected one 3-bit mask per polar cell")
        if 0 in masks:
            return arb.pos_inf()
        active = tuple((index, c) for index, c in enumerate(coeff) if not c.is_zero())
        nonnegative = {MISMATCH, SIGNED_LOSS, LOSS, *range(ANCHOR_START, len(coeff))}

        def cost_floor(row, price):
            pieces = (
                max(arb(0), (c * row[k]).lower()) if k in nonnegative and c >= 0
                else (c * row[k]).lower()
                for k, c in active
            )
            return (price.lower() + sum(pieces)).lower()

        total = self._tail_dual_lower(coeff, prices) - sum(prices) / 3
        for weight, rows, means, mask in zip(self.weights, self.features, self.mean_features, masks, strict=True):
            labels = tuple(label for label in range(3) if mask & (1 << label))
            averages = tuple(prices[i] + sum(c * means[i][k] for k, c in active) for i in labels)
            minimum = min(cost_floor(rows[i], prices[i]) for i in labels)
            baseline_index = min(range(len(labels)), key=lambda n: averages[n].mid())
            baseline_label = labels[baseline_index]
            correction = min(
                (
                    prices[i] - prices[baseline_label]
                    + sum(c * (rows[i][k] - rows[baseline_label][k]) for k, c in active)
                ).lower()
                for i in labels if i != baseline_label
            ) if len(labels) > 1 else arb(0)
            baseline = cost_floor(means[baseline_label], prices[baseline_label]) + min(arb(0), correction)
            total += weight * max(minimum, baseline.lower())
        return total.lower()

    def midpoint_arrays(self):
        """Diagnostic arrays of positions, Gaussian masses, and features."""
        import numpy as np

        def mid(x):
            return float(x.mid())

        return (
            np.array([[mid(x), mid(y)] for x, y in self.boxes]),
            np.array([mid(w) for w in self.weights]),
            np.array([[[mid(x) for x in row] for row in rows] for rows in self.mean_features]),
        )


def min_abs(value):
    lower, upper = value.lower(), value.upper()
    if lower > 0:
        return lower
    if upper < 0:
        return -upper
    return arb(0)
