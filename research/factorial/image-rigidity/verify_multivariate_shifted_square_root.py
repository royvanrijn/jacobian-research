"""Exact shifted Hankel examples in MULTIVARIATE_SHIFTED_SQUARE_ROOT.md.

Run with CPython 3.12 and python-flint 0.9.0. All arithmetic is rational.
"""

from math import factorial

from flint import fmpq as Q
from flint import fmpq_mat as Matrix
from flint import fmpq_poly as Polynomial

ROWS = ((1, 0), (1, 2), (1, 2), (50, 48))


def coefficients(n):
    """Constant-normalized factorial coefficients before dilation."""
    p = []
    for k in range(n + 1):
        a = Q(factorial(n), factorial(k) * factorial(n - k))
        for u, v in ROWS:
            a *= Q(factorial(n * u + k * (v - u)), factorial(n * u))
        p.append(a)
    return p


def scaled_pair(n):
    low = coefficients(n)
    q = n / low[1]
    a = [c * q**i for i, c in enumerate(low)]
    b = [c * q**i for i, c in enumerate(coefficients(n + 1))]
    assert Polynomial(a).gcd(Polynomial(b)) == 1
    return a, b


def quotient(a, b):
    """Series division through the degree of a, with b[0] = 1."""
    assert b[0] == 1 and len(b) >= len(a)
    out = []
    for i, c in enumerate(a):
        out.append(c - sum(b[i - j] * out[j] for j in range(i)))
    return out


def root(p):
    assert p[0] == 1
    w = [Q(1)]
    for i in range(1, len(p)):
        w.append((p[i] - sum(w[j] * w[i - j] for j in range(1, i))) / 2)
    return w


def reversed_value(p, x):
    result = Q(0)
    for c in p:
        result = result * x + c
    return result


def minor(w, size, offset):
    return Matrix([[w[i + j + offset] for j in range(size)]
                   for i in range(size)]).det()


def positive_example():
    n = 15
    a, b = scaled_pair(n)
    s = Q(26, 5)
    assert reversed_value(a, -s) > 0
    z = Polynomial([0, 1])

    # Exact coefficients of x q^n F_n((x-s)/q) and q^m F_m((x-s)/q).
    def translate(p):
        return sum(c * (z - s)**(len(p) - 1 - k) for k, c in enumerate(p))

    low = list(reversed((z * translate(a)).coeffs()))
    high = list(reversed(translate(b).coeffs()))
    w = root(quotient(low[:n + 1], high))
    for offset in (0, 1):
        for size in range(1, 9):
            assert minor(w, size, offset) > 0
    print("n=15: admissible 26/5, all 16 leading minors positive, gcd 1")


def determinant_polynomial(p, size):
    """Interpolate det K on integer shifts, omitting the Pascal congruence."""
    degree = size**2
    values = []
    for s in range(degree + 1):
        u = [p[0]] + [p[j] + s * p[j - 1] for j in range(1, 2 * size)]
        values.append(minor(root(u), size, 1))
    # Newton interpolation, with divided differences on consecutive integers.
    result = Polynomial()
    basis = Polynomial([1])
    z = Polynomial([0, 1])
    for k in range(degree + 1):
        result += values[0] * basis
        basis *= z - k
        values = [(v - u) / (k + 1) for u, v in zip(values, values[1:])]
    assert result.degree() == degree
    return result


def negative_example():
    n = 24
    a, b = scaled_pair(n)
    assert reversed_value(b, -6) < 0
    p = quotient(a, b)
    assert p[1] > 0 and p[1]**2 < p[2]
    print("n=24: r < 6, reversed ordering excluded, gcd 1")
    for size, left, right in ((3, -p[1], Q(1, 4)),
                              (5, Q(1, 4), Q(5, 2)),
                              (9, Q(5, 2), Q(6))):
        f = determinant_polynomial(p, size)
        # Homogenize f at (left + right*x, 1 + x) by Horner's rule.
        top = Polynomial([left, right])
        bottom = Polynomial([1, 1])
        d = f.degree()
        g = Polynomial([f[d]])
        for i in range(1, d + 1):
            g = g * top + f[d - i] * bottom**i
        assert all(g[i] < 0 for i in range(d + 1))
        print(f"size {size}, [{left},{right}]: all {d + 1} coefficients negative")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the exact checks")
    positive_example()
    negative_example()
