"""Directed Hermite-transport tests for balanced three-cell candidates.

A head is label-major and contains absolute orthonormal Hermite coefficients
of the indicators, excluding the fixed constant 1/3. In degree m use the
order (m,0), (m-1,1), ..., (0,m). The first five entries are therefore
x, y, (x^2-1)/sqrt(2), xy, (y^2-1)/sqrt(2).

All finite tests enclose the entire input box using Arb. Passing a test is
only a necessary condition on an actual maximizing partition.
"""

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache

from flint import arb, ctx


def _ball(value):
    if isinstance(value, arb):
        return value
    if isinstance(value, (tuple, list)):
        lo, hi = map(_ball, value)
        if lo > hi:
            raise ValueError("Reversed interval")
        return lo.union(hi)
    return arb(str(value)) if isinstance(value, Fraction) else arb(value)


def _square(value):
    return (value.abs_lower()**2).union(value.abs_upper()**2).nonnegative_part()


def _dot(left, right):
    return sum(a*b for a, b in zip(left, right, strict=True))


def _matvec(rows, values):
    return tuple(sum((values[column]*coefficient for column, coefficient in row), arb(0))
                 for row in rows)


def _transpose(rows, columns):
    transposed = [[] for _ in range(columns)]
    for index, row in enumerate(rows):
        for column, coefficient in row:
            transposed[column].append((index, coefficient))
    return transposed


def _chaoses(head):
    if len(head) != 3 or len({len(row) for row in head}) != 1:
        raise ValueError("Expected three equal-length label heads")
    size = len(head[0])
    degree = 0
    while (degree+1)*(degree+2)//2-1 < size:
        degree += 1
    if (degree+1)*(degree+2)//2-1 != size or degree < 2:
        raise ValueError("Supply all normalized coefficients through degree N >= 2")
    result = []
    for row in head:
        start = 0
        values = [(_ball(Fraction(1, 3)),)]
        for m in range(1, degree+1):
            values.append(tuple(map(_ball, row[start:start+m+1])))
            start += m+1
        result.append(tuple(values))
    return tuple(result), degree


@lru_cache(maxsize=128)
def _raising(degree, precision):
    """Sparse matrices of -a_e^* L_J for the two coordinate directions."""
    output = [[[] for _ in range(degree+2)] for _ in range(2)]
    for b in range(degree+1):
        a = degree-b
        moves = []
        if a:
            moves.append((b+1, arb(a*(b+1)).sqrt()))
        if b:
            moves.append((b-1, -arb(b*(a+1)).sqrt()))
        for y_degree, coefficient in moves:
            output[0][y_degree].append((b, coefficient*arb(degree-y_degree+1).sqrt()))
            output[1][y_degree+1].append((b, coefficient*arb(y_degree+1).sqrt()))
    return output


def _mode_energy(labels, degree):
    return sum(_square(value) for label in labels for value in label[degree])


def _psd_possible(diagonal_left, cross, diagonal_right):
    if diagonal_left < 0 or diagonal_right < 0:
        return False
    return not (diagonal_left.nonnegative_part().upper()*diagonal_right.nonnegative_part().upper()
                < _square(cross).lower())


def _maximum_index(start, ratio_squared):
    """Maximize a sequence whose exact successive ratio decreases to below one."""
    step = start
    while ratio_squared(step) > 1:
        step += 1
    return step


@lru_cache(maxsize=128)
def _tail_constants(degree, rho, precision):
    r = rho
    first = _maximum_index(
        degree, lambda m: r*r*(m+1)*(m+2)/(m*m))
    # The diagonal term uses the same scalar sequence starting from m=N.
    diagonal = _maximum_index(
        degree, lambda m: (r*Fraction((m+1)*(m+2), m*m))**2)
    off = _maximum_index(
        degree-1, lambda m: r*r*Fraction((m+2)**2*(m+3), m*m*(m+1)))
    first_sup = _ball((1-r)*r**first*first)*arb(first+1).sqrt()
    diagonal_sup = _ball((1-r)*r**diagonal*diagonal**2*(diagonal+1))
    off_sup = _ball((1-r)**2*r**off*off*(off+1))*arb((off+1)*(off+2)).sqrt()
    return first_sup, 4*diagonal_sup, off_sup


@dataclass(frozen=True)
class TransportEnclosures:
    """Head forms and nonnegative scalar tail bounds in Gaussian units."""

    residual: arb
    first: tuple
    first_error: arb
    hessian: tuple
    hessian_error: arb
    label_residuals: tuple
    label_cross_residuals: tuple

    def possible(self):
        if any(value < 0 for value in self.label_residuals) or self.residual < 0:
            return False
        for (i, j), cross in zip(((0, 1), (0, 2), (1, 2)), self.label_cross_residuals, strict=True):
            if not _psd_possible(self.label_residuals[i], cross, self.label_residuals[j]):
                return False
        if any(value.abs_lower() > self.first_error.upper() for value in self.first):
            return False
        h11, h12, h22 = self.hessian
        # The unknown true tail has directional magnitude <= error * |w|^2.
        # Hence this 2x2 matrix must be PSD for the true head.
        upper_error = self.hessian_error.upper()
        return _psd_possible(upper_error-h11, -h12, upper_error-h22)


def transport_enclosures(head, rho=Fraction(3, 4)):
    """Evaluate MP1–MP4 on a moment box with a complete head through degree N."""
    rho = Fraction(rho)
    if not 0 < rho < 1:
        raise ValueError("Expected an interior positive correlation")
    labels, degree = _chaoses(head)
    energies = [_mode_energy(labels, m) for m in range(degree+1)]
    label_residuals = tuple(
        _ball(Fraction(1, 3))-
        sum(_square(value) for values in label for value in values)
        for label in labels)
    # Pair residue correlations are exact Gram entries because f_i f_j=0
    # almost everywhere for distinct labels. Every 2x2 submatrix must be PSD.
    cross_residuals = tuple(
        -sum(_dot(labels[i][m], labels[j][m]) for m in range(degree+1))
        for i, j in ((0, 1), (0, 2), (1, 2)))
    # W_0 is exactly 1/3 for the balanced three labels.
    residual = _ball(Fraction(2, 3))-sum(energies[1:])
    remainder = residual.nonnegative_part()
    first_sup, diagonal_sup, off_sup = _tail_constants(degree, rho, ctx.prec)
    first_error = first_sup*(remainder*(remainder+energies[-1])).nonnegative_part().sqrt()
    off_mass = (remainder*(remainder+energies[-1]+energies[-2])).nonnegative_part().sqrt()
    hessian_error = diagonal_sup*remainder+2*off_sup*off_mass

    raising = [_raising(m, ctx.prec) for m in range(degree+1)]
    lowering = [tuple(_transpose(rows, m+1) for rows in directions)
                for m, directions in enumerate(raising)]
    weights = [_ball((1-rho)*rho**m) for m in range(degree+1)]
    first = [arb(0), arb(0)]
    hessian = [arb(0), arb(0), arb(0)]
    for label in labels:
        up = [tuple(_matvec(rows, label[m]) for rows in directions)
              for m, directions in enumerate(raising)]
        for m in range(1, degree):
            for axis in range(2):
                first[axis] += weights[m]*_dot(label[m+1], up[m][axis])
        for m in range(1, degree+1):
            down = tuple(_matvec(rows, label[m]) for rows in lowering[m-1])
            for index, (axis, other) in enumerate(((0, 0), (0, 1), (1, 1))):
                diagonal_inner = (_dot(down[axis], down[other]) if axis != other
                                  else sum(map(_square, down[axis])))
                diagonal_outer = (_dot(up[m][axis], up[m][other]) if axis != other
                                  else sum(map(_square, up[m][axis])))
                hessian[index] += 2*(weights[m-1]*diagonal_inner-weights[m]*diagonal_outer)
                if m+2 <= degree:
                    cross = _dot(label[m+2], _matvec(raising[m+1][other], up[m][axis]))
                    if axis == other:
                        cross *= 2
                    else:
                        cross += _dot(label[m+2], _matvec(raising[m+1][axis], up[m][other]))
                    hessian[index] += (weights[m]-weights[m+1])*cross
    return TransportEnclosures(residual, tuple(first), first_error, tuple(hessian),
                               hessian_error, label_residuals, cross_residuals)


def transport_possible(head, rho=Fraction(3, 4)):
    """Return False only when a necessary transport or Parseval condition fails."""
    return transport_enclosures(head, rho).possible()
