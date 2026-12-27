"""Exact coefficient test in MULTIVARIATE_THREE_MOMENT_FACTORS.md.

The variable of every integer polynomial is H-3. Requires python-flint 0.9.0.
"""

from math import factorial, lcm, prod

from flint import fmpq as Q
from flint import fmpq_poly, fmpz_poly

N = 24
M = N + 1
H = fmpz_poly([3, 1])
ONE = fmpz_poly([1])


def exact(u, v):
    q, remainder = divmod(u, v)
    if remainder:
        raise ArithmeticError("Inexact polynomial division")
    return q


def numerator(j, k):
    return (factorial(j + k) // factorial(j)) ** 2 // factorial(k)


def factor(j, r):
    return (j * H - 2 * r + 2) * (j * H - 2 * r + 1)


def denominator(j, k):
    return prod((factor(j, r) for r in range(1, k + 1)), start=ONE)


def moment_fractions():
    """Common positive multiple of -[z^(i+2)](P_m/P_n)/(i+1)."""
    lower = [denominator(N, k) for k in range(N + 1)]
    upper = [denominator(M, k) for k in range(N + 1)]
    den = [
        upper[k] * prod(
            (factor(N, r) ** (k // r) for r in range(1, k + 1)), start=ONE
        )
        for k in range(N + 1)
    ]
    b = []
    for k in range(N + 1):
        a = exact(den[k], upper[k]) * numerator(M, k)
        for j in range(1, k + 1):
            multiplier = exact(den[k], lower[j] * den[k - j])
            a -= multiplier * b[k - j] * numerator(N, j)
        b.append(a)
    scale = lcm(*range(1, N))
    return [
        (-b[k] * (scale // (k - 1)), den[k]) for k in range(2, N + 1)
    ]


def direct(n, rows):
    """Constant-normalized polynomial from the original exponent columns."""
    a = []
    for k in range(n + 1):
        x = Q(factorial(n), factorial(k) * factorial(n - k))
        for u, v in rows:
            x *= Q(factorial((n - k) * u + k * v), factorial(n * u))
        a.append(x)
    return fmpq_poly(a)


def ratio(rows):
    a = direct(N, rows)
    b = direct(M, rows)
    if a.gcd(b) != 1:
        raise ArithmeticError("Unexpected common factor")
    c = []
    for i in range(N + 1):
        c.append(b[i] - sum(a[k] * c[i - k] for k in range(1, i + 1)))
    return [-c[k] / (k - 1) for k in range(2, N + 1)]


def check_examples(fractions):
    for height in (3, 50):
        moments = ratio([(1, 0), (1, 2), (1, 2), (height, height - 2)])
        for k, (p, q) in enumerate(fractions):
            if p(height - 3) != q(height - 3) * moments[k] * lcm(*range(1, N)):
                raise ArithmeticError("Symbolic and factorial moments differ")
    a, b, c = ratio([(1, 0), (1, 2), (50, 49)])[:3]
    if not (a > 0 and a * c - b * b < 0):
        raise ArithmeticError("Expected obstruction to the divided test")
    print("Direct moments agree at H=3,50. Opposite unit gaps fail the test.")


def check_minors(fractions, shift):
    """Fraction-free elimination after multiplying each row by a positive D."""
    size = (len(fractions) + 1 - shift) // 2
    matrix = []
    for i in range(size):
        row_den = fractions[i + shift + size - 1][1]
        row = []
        for j in range(size):
            p, q = fractions[i + j + shift]
            row.append(p * exact(row_den, q))
        matrix.append(row)
    previous = ONE
    count = 0
    degrees = []
    for k in range(size):
        pivot = matrix[k][k]
        if pivot[0] <= 0 or any(c < 0 for c in pivot):
            raise ArithmeticError(f"Minor sign at shift {shift}, size {k+1}")
        degrees.append(pivot.degree())
        count += pivot.degree() + 1
        for i in range(k + 1, size):
            for j in range(k + 1, size):
                value = pivot * matrix[i][j] - matrix[k][j] * matrix[i][k]
                matrix[i][j] = exact(value, previous)
        previous = pivot
    print(f"shift {shift}, minor degrees {degrees}, {count} coefficients")
    return count


if __name__ == "__main__":
    data = moment_fractions()
    check_examples(data)
    total = sum(check_minors(data, j) for j in (0, 1))
    print(f"PASS all H >= 3, {total} coefficient signs")
