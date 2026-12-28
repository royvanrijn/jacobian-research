"""Exact ranks on a rational chart of the joint K3 orbit. See K3_PERIOD_EXPONENTIALS.md."""

from math import lcm

from sympy import Dummy, Float, Matrix, Poly, QQ, Rational, ZZ, eye, sqrt, symbols, sympify, zeros
from sympy.matrices.normalforms import smith_normal_decomp


def relation_lattice(variables, fractions, field=QQ):
    """Use polynomial (numerator, denominator) pairs over QQ or a QQ algebraic field.

    Return ranks modulo algebraic and rational constants, respectively, and
    a list of (integer vector, rational constant) for a saturated basis of
    the relations modulo Q. Input functions must already use common charts.
    """
    if field != QQ and not field.is_AlgebraicField:
        raise ValueError("use QQ or QQ.algebraic_field(...)")
    variables = tuple(variables) or (Dummy(),)

    def polynomial(expr):
        expr = sympify(expr)
        if expr.has(Float):
            raise ValueError("use exact coefficients")
        return Poly(expr, *variables, domain=field)

    pairs = [(polynomial(p), polynomial(q)) for p, q in fractions]
    common = polynomial(1)
    for _, q in pairs:
        if q.is_zero:
            raise ZeroDivisionError("denominator vanishes on the chart")
        common = common.lcm(q)
    common = common.monic()
    pivot = common.LM().exponents
    n = len(pairs)
    rows = {}
    constants = []

    def record(col, monomial, value):
        # Algebraic numbers are represented in descending powers. Store
        # power zero separately only for the coefficient of 'common'.
        coeffs = [value] if field == QQ else value.to_list()
        for power, coeff in enumerate(reversed(coeffs)):
            if coeff and (monomial is not None or power):
                rows.setdefault((monomial, power), [0] * n)[col] = Rational(coeff)
        return Rational(coeffs[-1]) if coeffs else Rational(0)

    for i, (p, q) in enumerate(pairs):
        g = p * common.exquo(q)
        a = g.as_dict(native=True).get(pivot, field.zero)
        constants.append(record(i, None, a))
        for monomial, value in (g - common.mul_ground(a)).as_dict(native=True).items():
            record(i, monomial, value)

    nonconstant = [row for (monomial, _), row in rows.items() if monomial is not None]
    rank_mod_k = Matrix(nonconstant).rank() if nonconstant else 0
    integral = []
    for row in rows.values():
        scale = lcm(*(Rational(c).q for c in row))
        integral.append([scale * c for c in row])

    if integral:
        a = Matrix(integral)
        diagonal, left, right = smith_normal_decomp(a, domain=ZZ)
        assert left * a * right == diagonal and abs(right.det()) == 1
        rank = sum(d != 0 for d in diagonal.diagonal())
        assert diagonal.is_diagonal() and all(diagonal[i, i] for i in range(rank))
        assert a * right[:, rank:] == zeros(a.rows, n - rank)
    else:
        rank, right = 0, eye(n)
    relations = []
    for j in range(rank, n):
        vector = tuple(right[:, j])
        constant = sum(c * m for c, m in zip(constants, vector))
        relations.append((vector, constant))
    return rank_mod_k, rank, relations


def run_tests():
    from sympy import I, cancel

    u, v, w = symbols("u v w")
    K = QQ.algebraic_field(sqrt(2), I)

    def check(values, ranks, field=QQ):
        pairs = [sympify(x).as_numer_denom() for x in values]
        a, b, basis = relation_lattice((u, v, w), pairs, field)
        assert (a, b) == ranks and len(basis) == len(values) - b
        for vector, c in basis:
            assert cancel(sum(m * x for m, x in zip(vector, values)) - c) == 0
        return basis

    check([], (0, 0))
    check([0, Rational(2, 3)], (0, 0))
    check([u, u + 1], (1, 1))
    check([u, -1 / u], (2, 2))
    check([u, sqrt(2) * u, u + sqrt(2), u + I, 2 * u + sqrt(2) + I], (2, 4), K)
    check([u, 1 / (u + v), u / (u + v), v / (u + v)], (3, 3))
    check([u, v, u*v, u, w, u*w, u, u**2, u, I, I*u], (7, 8), K)
    check([u, v, u*v, u, w, u*w, u, u**2, u, I, I*u, u, sqrt(-3), sqrt(-3)*u],
          (8, 10), QQ.algebraic_field(I, sqrt(-3)))
    basis = check([2*u, 3*u + Rational(1, 2)], (1, 1))
    assert basis[0] in [((3, -2), -1), ((-3, 2), 1)]
    check([u + Rational(1, 2), u, u + sqrt(2)], (1, 2), K)
    check([1 / (u + I), I / (u + I), u / (u + I)], (2, 2), K)
    assert relation_lattice((), [(sqrt(2), 1), (0, 1)], K)[:2] == (0, 1)
    # Split models of the quadric chart, not Betti bases of given surfaces.
    t = symbols("t:19")
    lines = (1, *t, -sum(x**2 for x in t) / 2)
    for denoms, expected in [([1], 20), ([1, 1], 20), ([1, t[0]], 40)]:
        ratios = [(x, d) for d in denoms for x in lines]
        assert relation_lattice(t, ratios)[:2] == (expected, expected)
    conic = (1, u, u**2)
    check([x*y for x in conic for y in conic], (4, 4))
    segre = (1, u, v, u*v)
    check([x*y for x in segre for y in segre], (8, 8))
    for invalid, error in [((u, u-u), ZeroDivisionError), ((0.5, 1), ValueError)]:
        try:
            relation_lattice([u], [invalid])
        except error:
            continue
        raise AssertionError("invalid input accepted")
    print("Exact chart tests passed, including the five Kummer rows (8, 10).")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    run_tests()
