"""Exact elimination for e = 2 mod 3 in OREVKOV_SERIES_JACOBIAN_OBSTRUCTIONS.md.

Run with Python 3.12 and python-flint 0.9.0. No external data or sampled
roots. Every polynomial division used to discard a factor is checked.
"""

from functools import cache
from math import comb, factorial, lcm

from flint import fmpq, fmpq_mpoly_ctx, fmpz_poly

R = fmpq_mpoly_ctx.get(("e", "u", "c", "l", "V", "m", "b", "h", "X", "Y"))
E, U, C, L, V, M, B, H, X, Y = R.gens()
ONE = E**0
ZERO = ONE - ONE
N = 3 * E + 1
D = U**2 - 1


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def monic(p):
    require(bool(p), "unexpected zero polynomial")
    return p / p.leading_coefficient()


def safe_factor(f):
    """Only for e >= 2 and u not in {0, 1, -1}."""
    if f in (U, U - 1, U + 1):
        return True
    # Positive linear polynomials in the index.
    return (f.degrees() == (1,) + (0,) * 9 and f.leading_coefficient() > 0
            and 2 * f.leading_coefficient() + f.to_dict().get((0,) * 10, 0) > 0)


def check_denominator(p):
    require(bool(p), "zero denominator")
    for f, _ in p.factor()[1]:
        require(safe_factor(monic(f)), f"unsafe denominator {f}")


def strip(p):
    """Delete ONLY units on the indicated chart, with multiplicity."""
    g = monic(p)
    for f in (U, U - 1, U + 1, E, E + 1, E + 2, E + 4, 3 * E - 1, 3 * E + 1):
        require(safe_factor(monic(f)), "unsafe cancellation")
        while not g % f:
            g = g // f
    return monic(g)


class Fraction:
    """Rational function over Q. Pivots must be justified before division."""

    def __init__(self, numerator, denominator=ONE):
        num, den = numerator + ZERO, denominator + ZERO
        require(bool(den), "zero denominator")
        common = num.gcd(den)
        num, den = num // common, den // common
        self.num = num / den.leading_coefficient()
        self.den = monic(den)

    def __add__(self, other):
        return Fraction(self.num * other.den + other.num * self.den, self.den * other.den)

    def __mul__(self, p):
        return Fraction(self.num * p, self.den)

    def divide(self, p):
        check_denominator(p + ZERO)
        return Fraction(self.num, self.den * p)


@cache
def moment(r, j, t=0):
    """Normalized moment of (y-u)^(n+j) at exponent A_r+t."""
    a = 1 + (4 * E - r) / 3
    k = N + j
    require(7 + j >= 0, "negative moment index at e=2")
    if t > 0:
        first = moment(r, j, t - 1) * (k + 1 - 2 * (a + t - 1))
        second = moment(r, j - 1, t - 1) * (k * U)
        return (first + second).divide(2)
    if t < 0:
        raised = (moment(r, j + 2, t + 1) + moment(r, j + 1, t + 1) * (2 * U)
                  + moment(r, j, t + 1) * D)
        return raised.divide(a + t)
    # Weight zero has already forced X_0=0. Scale Y_0 to one.
    if j == 0:
        return Fraction(X if r else ZERO)
    if j == -1:
        return Fraction(Y if r else ONE)
    if j > 0:
        rhs = (moment(r, j - 1) * (-2 * U * (k - a))
               + moment(r, j - 2) * (-(k - 1) * D))
        return rhs.divide(k + 1 - 2 * a)
    rhs = (moment(r, j + 2) * (-(k + 3 - 2 * a))
           + moment(r, j + 1) * (-2 * U * (k + 2 - a)))
    return rhs.divide((k + 1) * D)


def choose(x, count):
    product = ONE
    for i in range(count):
        product *= x - i
    return product / factorial(count)


@cache
def condition(w):
    """A necessary coefficient of the exact differential, before elimination."""
    require(1 <= w <= 6, "only the first seven layers are modelled")
    result = Fraction(ZERO)
    for j in range(w // 4 + 1):  # psi, monic term or next term
        for i in range(w // 2 + 1):  # -m a^2 in beta
            for s in range(w // 3 + 1):  # -b a in beta
                for q in range(w // 2 + 1):  # linear terms of t
                    p = w - 4 * j - 2 * i - 3 * s - 2 * q  # quadratic terms of t
                    if p < 0:
                        continue
                    weight = (H**j * choose(E - j, i) * choose(E - j - i, s)
                              * (-M)**i * (-B)**s * (-2)**p * (-1)**q
                              / (factorial(p) * factorial(q)))
                    # Expand c*y-l and V-m*(y-u) in powers of y-u.
                    for k in range(p + 1):
                        for z in range(q + 1):
                            term = (weight * comb(p, k) * comb(q, z) * C**k
                                    * (U * C - L)**(p - k) * (-M)**z * V**(q - z))
                            offset = k + z - 3 * j - i - 2 * s
                            result += moment(w % 3, offset, p + q - w // 3) * term
    check_denominator(result.den)
    return monic(result.num)


def coefficients(p, index):
    blocks = [{} for _ in range(p.degrees()[index] + 1)]
    for powers, value in p.to_dict().items():
        key = list(powers)
        degree, key[index] = key[index], 0
        blocks[degree][tuple(key)] = value
    return [R.from_dict(block) for block in blocks]


def plug(p, index, value):
    """Clear the denominator by the full degree in the substituted variable."""
    check_denominator(value.den)
    blocks = coefficients(p, index)
    return strip(sum(a * value.num**i * value.den**(len(blocks) - 1 - i)
                     for i, a in enumerate(blocks)))


def parts(p):
    """Coefficients of a linear form in X,Y."""
    require(all(t[8] + t[9] == 1 for t in p.monoms()), "nonlinear moment condition")
    return p.derivative(8), p.derivative(9)


def rows():
    p, q = parts(condition(2))
    require(all(t[4] + t[5] <= 1 for f in (p, q) for t in f.monoms()), "nonlinear weight two")
    a, b = p.derivative(4), p.derivative(5)
    x, y = q.derivative(4), q.derivative(5)
    f, g = p - a * V - b * M, q - x * V - y * M
    determinant = a * y - b * x
    check_denominator(determinant)
    v = Fraction(b * g - f * y, determinant)
    m = Fraction(x * f - a * g, determinant)
    require(monic(determinant) == (E + 1) * (E + 4) * D**2, "weight two determinant")
    require(m.num * (3 * D) == m.den * N * (U * (C**2 + L**2) - 2 * C * L), "m formula")

    def first_two(poly):
        return plug(plug(poly, 4, v), 5, m)

    linear = first_two(condition(3))
    const, pivot = coefficients(linear, 6)
    check_denominator(pivot)
    require(monic(pivot) == U * D, "weight three pivot")
    lower = Fraction(-const, pivot)
    require(condition(1) == monic((E + 2) * L * X + 3 * N * (U * L - C) * Y),
            "weight one identity")
    a, b = parts(condition(1))
    x, y = parts(condition(4))
    # The moment vector for class one is nonzero and annihilates both rows.
    constraints = [a * y - b * x, *parts(condition(5)), condition(6)]
    return [plug(first_two(row), 6, lower) for row in constraints]


def projective_pair(forms, i, j):
    """An h-free homogeneous condition on [c:lambda], with no division by a pivot."""
    f, a = coefficients(forms[i], 7)
    g, b = coefficients(forms[j], 7)
    poly = strip(f * b - g * a)
    degree = poly.degrees()[2]
    require(all(sum(t[2:4]) == degree and not any(t[4:]) for t in poly.monoms()),
            "unexpected variable or lost point at infinity")
    # Keep the full homogeneous degree. Vanishing at infinity forces the
    # highest coefficient of BOTH polynomials to vanish after specialization.
    return sum(coefficients(poly, 3))


def split_resultant(p, q):
    res = strip(p.resultant(q, 2))
    constant, pieces = res.factor()
    product = ONE * constant
    factors = []
    for factor, exponent in pieces:
        product *= factor**exponent
        require(exponent == 1 and factor.degrees()[1] > 0, "unhandled factor")
        terms = {}
        for powers, val in factor.to_dict().items():
            i, j, *rest = powers
            require(j % 2 == 0 and not any(rest), "expected polynomial in e,u^2")
            terms[(i, j // 2, *rest)] = val
        factors.append(R.from_dict(terms))
    require(product == res and len(factors) == 2, "unexpected factor count")
    return res, sorted(factors, key=lambda g: g.degrees()[0])


def integer_coefficients(g):
    """Integer polynomials in e, ordered by increasing power of u^2."""
    denominator = lcm(*(int(a.denominator) for a in g.coeffs()))
    cleared = g * denominator
    require(all(a.denominator == 1 for a in cleared.coeffs()), "inexact clearing")
    require(not any(cleared.degrees()[2:]), "unexpected variables")
    by_degree = coefficients(cleared, 1)
    return [fmpz_poly([int(a.to_dict().get((0,) * 10, 0)) for a in coefficients(p, 0)])
            for p in by_degree]


def certify_pair(g, h, start):
    """Certify nonvanishing at integers >=5 by forward differences at start."""
    eg, tg = g.degrees()[:2]
    eh, th = h.degrees()[:2]
    degree = eg * th + eh * tg
    left, right = integer_coefficients(g), integer_coefficients(h)

    def evaluate(e):
        a = fmpz_poly([f(e) for f in left])
        b = fmpz_poly([f(e) for f in right])
        require(a.degree() == tg and b.degree() == th, "degree drop at interpolation point")
        return a.resultant(b)

    for e in range(5, start):
        require(evaluate(e) != 0, f"zero at {e}")
    values = [evaluate(e) for e in range(start, start + degree + 1)]
    require(values[0] != 0, "zero at start")
    first = values[0]
    nonzero = 0
    while values:
        if values[0]:
            require((values[0] > 0) == (first > 0), "forward difference sign")
            nonzero += 1
        values = [b - a for a, b in zip(values, values[1:])]
    print(f"PASS ({eg},{tg}) x ({eh},{th}): degree <= {degree}, "
          f"start {start}, {nonzero} nonzero differences")


def controls():
    """Compare the shifted recurrence with direct expansion at e=2."""
    y, s = fmpq_mpoly_ctx.get(("y", "s")).gens()
    d = y**2 - 1

    def binom(x, j):
        a = fmpq(1)
        for k in range(j):
            a = a * (x - k) / (k + 1)
        return a

    def power(j, a, sign):
        if sign:  # coefficient at y=1, with reflection for y=-1
            r = int(a)
            return sign**(j+1) * sum(comb(j, k) * fmpq(2)**(1 - 2*r + k)
                                     * binom(-r, r-1-k) for k in range(min(r, j+1)))
        if j % 2:
            return fmpq(0)
        x = fmpq(1)
        for k in range(2, j+1, 2):
            x = x * (k-1) / (k+1-2*a)
        return x

    def apply(poly, w, a, sign):
        return sum(v * power(j, a, sign) for (j, k), v in poly.to_dict().items() if k == w)

    for w in range(1, 7):
        r = w % 3
        u = 2 if r else 0
        z = y - u
        alpha = 1 + fmpq(8-w, 3)
        base = 1 + fmpq(8-r, 3)
        for sign in ((1, -1) if r == 2 else (0,)):
            x = apply(z**7, 0, base, sign)
            yy = apply(z**6, 0, base, sign)
            ratio = None
            for c, l, v, m, b, h in ((1, 2, 3, 5, 7, 11), (0, 3, 2, 4, 1, 6), (2, 0, -3, 1, 0, 0)):
                beta = z**3 - m * z**2 * s**2 - b * z * s**3
                tail = 2 * s * (c*y-l) + s**2 * (v-m*z)
                numerator = z * (beta**2 + h * beta * s**4) * sum(
                    binom(-alpha, k) * tail**k * d**(w-k) for k in range(w+1))
                direct = apply(numerator, w, alpha+w, sign)
                sub = dict(enumerate((2, u, c, l, v, m, b, h, x, yy)))
                reduced = condition(w).subs(sub)
                require(reduced.is_constant(), "incomplete substitution")
                value = reduced.to_dict().get((0,)*10, fmpq(0))
                if direct and ratio is None:
                    ratio = value / direct
                require(value == (ratio or 1) * direct, "inconsistent coefficient")
            require(ratio, "vacuous coefficient comparison")
    for test in (lambda: check_denominator(E-20), lambda: certify_pair(U-E, U-20, 22)):
        try:
            test()
        except ArithmeticError as error:
            require(str(error).startswith(("unsafe denominator", "zero at 20")), "wrong control")
        else:
            raise ArithmeticError("accepted deliberately invalid input")
    print("PASS e=2 direct coefficient comparisons and rejection controls")


def check_coefficients():
    """Compare with polynomial reduction by a single exact differential."""
    z = X  # dummy for L=y-u, replaced before comparing to moments
    d = z**2 + 2 * U * z + D

    def power(base, exponent, w):
        # If B(0)=1 and f=B^a, use B f'=a B' f.
        f = [ONE]
        for j in range(1, w + 1):
            f.append(sum(((exponent + 1) * i - j) * base[i] * f[j-i]
                         for i in range(1, min(len(base), j+1))) / j)
        return f

    for w in range(1, 7):
        a = 1 + (4 * E - w) / 3
        k = w - w // 3
        p = [ONE, 2 * z * (C * (z + U) - L), z**2 * d * (V - M * z)]
        q = [ONE, ZERO, -M * z * d**2, -B * z * d**3]
        f = power(p, -a, w)

        def product(exponent, weight):
            g = power(q, exponent, weight)
            return sum(f[i] * g[weight-i] for i in range(weight+1))

        poly = product(E, w)
        if w >= 4:
            poly += H * z * d**4 * product(E-1, w-4)
        top = max(w + 2*k, poly.degrees()[8])

        # All three reductions use the same nonzero scale.
        def reduce_exact(t):
            t = coefficients(t, 8)
            t.extend([ZERO] * (top + 1 - len(t)))
            for j in range(top-1):
                m = N - w + 1 + j
                pivot = m * D
                check_denominator(pivot)
                for i in range(j+1, top+1):
                    t[i] = t[i] * pivot
                t[j+1] -= t[j] * 2 * U * (m + 1 - a - w)
                t[j+2] -= t[j] * (m + 2 - 2 * a - 2 * w)
            return t[-2:]

        x, y = reduce_exact(z**w * d**k), reduce_exact(z**(w-1) * d**k)
        f0, f1 = reduce_exact(poly)
        det = x[0] * y[1] - x[1] * y[0]
        check_denominator(det)
        first = f0 * y[1] - f1 * y[0]
        second = x[0] * f1 - x[1] * f0
        alt = first * X + second * Y if w % 3 else second
        old = condition(w)
        require(bool(alt), "zero alternative coefficient")
        common = old.gcd(alt)
        check_denominator(old // common)
        check_denominator(alt // common)
    print("PASS all six symbolic rows by differential reduction")


def check_transfer():
    """Adachi II (5.1) to (1), including the removable constant."""
    x, z, c, lam, q1, q2, u = fmpq_mpoly_ctx.get(("x", "z", "c", "l", "q1", "q2", "u")).gens()
    left, right = x + c + z + lam, x + c - z - lam
    t = left * right * ((left - right) / 2 - lam) + (q2 * right - q1 * left) / 2
    m, s = (q1 - q2) / 2, q1 + q2
    v = c**2 - lam**2 - s / 2
    expected = z * (x**2 - z**2) + 2 * z * (c*x - lam*z) + v*z - m*x
    require(t == expected - m*c - s*lam/2, "cubic transfer")
    require(t.derivative(1) != expected.derivative(1) - 3*s/2, "incorrect linear coefficient accepted")
    a = x - u*z
    require(a.derivative(0)*z.derivative(1) - a.derivative(1)*z.derivative(0) == 1,
            "affine determinant")
    print("PASS cubic substitution including s/2 and affine determinant")


def check():
    check_transfer()
    check_coefficients()
    controls()
    forms = rows()
    ab = projective_pair(forms, 0, 1)
    ac = projective_pair(forms, 0, 2)
    bc = projective_pair(forms, 1, 2)
    bd = projective_pair(forms, 1, 3)
    require([p.degrees()[2] for p in (ab, ac, bc, bd)] == [6, 6, 6, 7], "projective degrees")
    first, a = split_resultant(ab, ac)
    _, b = split_resultant(bc, bd)
    # e=2 is handled separately by the weight-zero condition.
    prev, cur = ONE, -U
    alpha = 11 * ONE / 3
    for j in range(1, 7):
        rhs = -2 * U * (j + 1 - alpha) * cur - j * D * prev
        prev, cur = cur, rhs / (j + 2 - alpha * 2).leading_coefficient()
    require(monic(cur) == monic(U * (13 * U**6 - 63 * U**4 + 135 * U**2 - 405)), "e=2 moment")
    require((cur // U).gcd(first.subs({0: 2})).is_constant(), "e=2 common root")
    print("PASS e=2: no common nonzero root")
    for i, g in enumerate(a):
        for j, h in enumerate(b):
            certify_pair(g, h, ((5, 182), (22, 354))[i][j])


if __name__ == "__main__":
    check()
