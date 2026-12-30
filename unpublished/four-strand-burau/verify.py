"""Exact calculations for the four-strand Burau image.

Run with python verify.py. Tested with Python 3.12.3 and SymPy 1.14.0.
No data files are needed. All input words and coefficient tables are below.
The code checks finite identities and lattice calculations. The group and
limit arguments connecting them are given in the paper.
"""

from functools import cache
from itertools import combinations, product
from math import gcd
from platform import python_version

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

if not __debug__:
    raise SystemExit("Run without -O so that all assertions are enabled.")


def equal(left, right):
    """Equality of rational matrices over Q(t)."""
    difference = (left - right).applyfunc(sp.cancel)
    assert difference.is_zero_matrix, difference


def zero(expr):
    difference = sp.cancel(expr)
    assert difference == 0, difference


def vanishes(expr, modulus):
    """Test zero at a cyclotomic specialization after checking the denominator."""
    num, den = sp.fraction(sp.cancel(expr))
    assert sp.gcd(den, modulus, t) == 1
    return sp.rem(num, modulus, t) == 0


def comm(g, h):
    return g * h * g.inv() * h.inv()


def star(matrix):
    return matrix.T.subs(t, 1/t)


def smith(columns):
    """Flatten each input matrix into a column and return nonzero invariants."""
    matrix = sp.Matrix.hstack(*(m.reshape(m.rows * m.cols, 1) for m in columns))
    diagonal = smith_normal_form(matrix, domain=sp.ZZ).diagonal()
    return [abs(d) for d in diagonal if d]


# Basic data over Z[t,t^(-1)]. Python row and column indices start at zero.
t = sp.Symbol("t")
I = sp.eye(3)
G = sp.Matrix([[1+t, -1, 0], [-t, 1+t, -1], [0, -t, 1+t]])
A, B, C = (I - I[:, j] * G[j, :] for j in range(3))
x = C * A.inv()
y = (B * x * B.inv()).applyfunc(sp.cancel)
T = (x.inv() * B * x).applyfunc(sp.cancel)
delta = (A * C * B)**2
L0 = A * B**4 * C * B**-4
f = sp.ones(3, 1)
g = sp.Matrix([t, t-1, -1])
S = sp.Matrix.hstack(I[:, 1], f, g)
c = t + 1/t
p = (1-c) * f + (1/t-1) * g
U = I - p * star(p) * G


def check_targets():
    e = sp.eye(4)
    one = sp.ones(4, 1)
    H = sp.diag(1, t, t**2, t**3)
    J = sp.Matrix(4, 4, lambda i, j: 1 if i == j else (-t if i > j else -1/t))
    u = H * one
    R = e[:, :3] - e[:, 1:]
    h = 1 + t + t**2 + t**3
    eta = sp.Matrix([1, 1+t, 1+t+t**2])
    equal(J * u, -t * (1+t) * one)
    equal(J.T * H.inv() * J * H, (1+t) * (1+1/t) * e)
    equal(star(R) * J * R, (1+1/t) * G)
    equal(R * eta, u - h * e[:, 3])
    equal(G * eta, h * I[:, 2])
    zero(R.row_join(u).det() - h)
    assert R.row_join(e[:, 3]).det() == 1

    for j, reduced in enumerate((A, B, C)):
        lee = e.copy()
        lee[j:j+2, j:j+2] = sp.Matrix([[1-t, t], [1, 0]])
        salter = H * lee * H.inv()
        equal(salter, lee.T)
        equal(salter * R, R * reduced)
        equal(salter * u, u)
        equal(star(salter) * J * salter, J)
        equal(lee.subs(t, 1/t) * J * lee.T, J)
        equal(star(reduced) * G * reduced, G)
        equal(reduced**2 - I, (t-1) * I[:, j] * G[j, :])
    equal((A * B * C)**4, t**4 * I)

    # The scalar lift condition is periodic in the exponent modulo four.
    for sign, j in product((-1, 1), range(4)):
        assert (sp.rem(1-sign*t**j, h, t) == 0) == (sign == 1 and j == 0)
    equal(U * eta - eta, -h * p * star(p)[2])
    print("Both conventions, integral lift and central scalar test passed")


def check_reflection():
    equal(star(S) * G * S, (1+t) * sp.diag(1, 1, c))
    equal(star(p) * G * p, sp.Matrix([[1+t]]))
    equal(star(U) * G * U, G)
    zero(U.det() + t)
    equal(U * B, B * U)
    equal(x * f, I[:, 1])
    equal(T, I - f * star(f) * G)
    equal(U.subs(t, 1), T.subs(t, 1))
    equal(U.subs(t, -1), I - sp.Matrix([5, 7, 5]) * sp.Matrix([[7, 0, -7]]))
    for value in (1, -1):
        equal(B.subs(t, value)**-14 * T.subs(t, value)**-35 * U.subs(t, value), I)

    Y = sp.diag(-t, 1)
    E = sp.diag(1, -1)
    Z = sp.Matrix([[1-c, -c*(t-1)], [1-1/t, c-1]])
    equal(Z**2, sp.eye(2))
    equal(B * S, S * sp.diag(-t, 1, 1))
    equal(T * S, S * sp.diag(1, Y))
    equal(delta * S, t**2 * S * sp.diag(-1, Z))
    equal(U * S, S * sp.diag(1, E * Z * Y * Z * E))

    for d in (8, 10, 18):
        modulus = sp.cyclotomic_poly(d, -t)
        assert vanishes((-t)**(d//2) + 1, modulus)
        conjugator = T**(d//2) * delta
        assert all(vanishes(z, modulus) for z in conjugator * f + t**2 * p)
        assert all(vanishes(z, modulus) for z in conjugator * T * conjugator.inv() - U)
        lift = B**-14 * T**-35 * conjugator * T * conjugator.inv()
        equal(lift.subs(t, 1), I)
    print("Integral reflection, W_0 at 1 and -1, and pure lifts at orders 8, 10 and 18 passed")


def check_disk():
    a, b = A[:2, :2], B[:2, :2]
    pi = sp.Matrix([[1, 0, -1], [0, 1, 0]])
    for original, folded in ((A, a), (B, b), (C, a)):
        equal(pi * original.subs(t, -1), folded.subs(t, -1) * pi)
    equal(pi.T * sp.Matrix([[0, -1], [1, 0]]) * pi, G.subs(t, -1))
    equal((a*b)**3, t**3 * sp.eye(2))
    equal((a*a*b)**2, t**3 * sp.eye(2))

    q = -t
    X = q + 1/q
    H = G[:2, :2] / (1+t)
    basis = sp.Matrix([[0, 1], [1, t/(1+t)]])
    L = a * b**4 * a * b**-4
    equal(star(basis) * H * basis, sp.diag(1, (1-X)/(2-X)))
    equal(b * basis, basis * sp.diag(q, 1))
    equal(star(L) * H * L, H)
    zero(L.det() - q**2)
    zero(L.trace()/q + X * (X**3 + X**2 - 2*X - 1))
    zero(L[0, 1] - (t-1)/t**2)
    M = basis.inv() * L * basis / q
    m2 = (2+X) * (X-1) / (2-X)
    zero(M[1, 0] * M[1, 0].subs(t, 1/t) * (X-1)/(2-X) - m2)
    zero(M[0, 0] * M[0, 0].subs(t, 1/t) - 1 - m2)

    for d, k, j in ((10, 5, 2), (18, 3, 6)):
        assert d // gcd(48, d) == k and -48 % d == j
        zero(comm(b**j, L).trace() - 2 - (2-q**j-q**-j) * m2)
        print(f"Order {d}, rotation order {k}, disk and trace identities passed")


def check_order_ten():
    """Fourth reflection and descent in the integral lattice at t of order five."""
    modulus = sp.cyclotomic_poly(5, t)

    def same(left, right):
        assert all(vanishes(z, modulus) for z in left - right)

    # Replace both inverses by integral representatives before reducing mod 5.
    h = 1+t+t**2+t**3
    assert vanishes(h+t**4, modulus) and vanishes(-t*h-1, modulus)
    assert vanishes((1+t)*(-t-t**3)-1, modulus)
    d4 = t * sp.Matrix([1, 1+t, 1+t+t**2])
    w = d4 - (t+t**3) * I[:, 2]
    basis = sp.Matrix.hstack(I[:, 0], I[:, 2], w)
    assert vanishes(h*basis.det() - (1+t), modulus)
    phi = -c
    form = G / (1+t)
    same(form * d4, -I[:, 2] / (1+t))
    same(star(d4) * form * d4, sp.eye(1))
    same(star(basis) * form * basis, sp.diag(1, 1, -phi))

    D = (I - d4 * star(d4) * G).applyfunc(sp.cancel)
    same(star(D) * form * D, form)
    same(A * D, D * A)
    same(B * D, D * B)
    same(C * D * C, D * C * D)
    same(D**2, t**2 * (A * B)**3)
    same(delta * A, C * delta)
    same(delta * C, A * delta)
    last = 1 + phi*(1+t)
    same((basis.inv() * D * basis)[2, :], sp.Matrix([[0, t, last]]))
    assert vanishes(last * last.subs(t, 1/t) - phi**2, modulus)
    cosine_sq = (2+phi)/4
    assert vanishes(phi*cosine_sq - 1 - 3*(phi-1)/4, modulus)
    assert vanishes(2*phi**2*cosine_sq - (phi+sp.Rational(1, 2))**2 - sp.Rational(1, 4), modulus)

    # Enumerate both images at the prime (1-t) and exclude the scalar -I.
    def image(generators):
        reduced = [m.subs(t, 1) % 5 for m in generators]
        seen = {tuple(I)}
        todo = [I]
        while todo:
            u = todo.pop()
            for generator in reduced:
                v = u * generator % 5
                if tuple(v) not in seen:
                    seen.add(tuple(v))
                    todo.append(v)
        return seen

    small = image((A, B, C))
    large = image((A, B, C, D))
    assert len(small) == 24 and len(large) == 120
    assert tuple(D.subs(t, 1) % 5) in large - small
    assert tuple(-I % 5) not in large
    print("Order-ten reflection, descent and mod-five images of sizes 24 and 120 passed")


def check_triangles():
    a, b = A[:2, :2], B[:2, :2]
    X, Y = a**2, b**2
    L = a * b**4 * a * b**-4
    equal(a * Y * a.inv(), t**3 * Y.inv() * X.inv())
    equal(b * X * b.inv(), t**3 * X.inv() * Y.inv())
    equal(L, t**6 * Y.inv() * X.inv() * Y**-3)
    equal(X * (a.inv() * Y * a) * Y, t**3 * sp.eye(2))
    for d, j in ((8, 8), (10, 5), (18, 3)):
        modulus = sp.cyclotomic_poly(d, -t)

        def scalar(m):
            return all(vanishes(z, modulus) for z in (m[0, 1], m[1, 0], m[0, 0]-m[1, 1]))

        assert all(vanishes(z, modulus) for z in A**d - I)
        assert all(vanishes(z, modulus) for z in (A * B)**(3*j) - I)
        assert vanishes(t**4+1, modulus) == (d == 8)
        assert all(scalar(m**(d//2)) for m in (X, Y, X * Y))
        # Deleting a strand inside the three-strand twist fails at order 18.
        assert scalar(a**(2*j)) == (d in (8, 10))
    print("Triangle relations, folded word for L and deleted twist tests passed")


def check_separation():
    modulus = sp.cyclotomic_poly(5, t)
    assert sp.Poly(modulus, t, modulus=2).is_irreducible
    parameter = multiplication_by_t(modulus)
    a, b = (evaluate(m[:2, :2], parameter) for m in (A, B))
    X, Y = a**2, b**2
    P = b**-48
    L = a * b**4 * a * b**-4
    Q = L * P * L.inv()
    assert P == Y and Q == Y.inv() * X**4 * Y * X**-4 * Y

    # Modulo two the 4-by-4 blocks represent elements of F_16.
    def scalar_mod_two(m):
        reduced = m % 2
        return (reduced[:4, 4:].is_zero_matrix and reduced[4:, :4].is_zero_matrix
                and reduced[:4, :4] == reduced[4:, 4:])

    # The central twist survives linearly, but must be invisible projectively.
    twist = (a * b)**3
    assert twist % 2 != sp.eye(8) and scalar_mod_two(twist)
    h = [P**i * Q * P**(-i-1) for i in range(5)]
    assert sp.prod(h) == sp.eye(8)
    for i in range(4):
        beta = b**(-48*i) * comm(P, L) * b**(48*i)
        assert beta == h[i].inv()
        assert not scalar_mod_two(beta)
    print("Cyclic generators and projective detection of all four D_j over F_16 passed")


def check_spectra():
    z = sp.Symbol("z")
    zero(x.charpoly(z).as_expr() - (z+t) * (z+1/t) * (z-1))
    for j, sign in ((0, -1), (2, 1)):
        equal(x * I[:, j], (-t)**sign * I[:, j])
        equal(G[j, :] * x, (-t)**sign * G[j, :])
    power = sp.Symbol("j", integer=True)
    difference = B.subs(t, -1) - I
    assert difference**2 == sp.zeros(3)
    cross = G.subs(t, -1) * (I + power * difference)
    assert cross.extract([0, 2], [0, 2]) == sp.Matrix([[power, -power], [-power, power]])
    print("Extremal spectral projections and cross terms passed")


# A quotient by a monic polynomial f with |f(0)| = 1 is represented
# faithfully by multiplication on the integral basis 1,t,...,t^(deg f-1).
# In particular the matrix of multiplication by t is unimodular.
def multiplication_by_t(modulus):
    poly = sp.Poly(modulus, t, domain=sp.ZZ)
    n = poly.degree()
    assert poly.LC() == 1 and abs(poly.TC()) == 1
    matrix = sp.zeros(n)
    matrix[1:, :-1] = sp.eye(n-1)
    matrix[:, -1] = -sp.Matrix(poly.all_coeffs()[:0:-1])
    assert abs(matrix.det()) == 1
    return matrix


def evaluate(matrix, parameter):
    """Substitute a multiplication matrix for t in a Laurent matrix."""
    @cache
    def monomial(j):
        return parameter**j

    def block(entry):
        result = sp.zeros(parameter.rows)
        for term in sp.cancel(entry).expand().as_ordered_terms():
            coefficient, j = term.as_coeff_exponent(t)
            assert coefficient.is_Integer and j.is_Integer
            result += coefficient * monomial(int(j))
        return result

    return sp.Matrix.vstack(*(sp.Matrix.hstack(*map(block, row)) for row in matrix.tolist()))


def triple(matrix):
    return sp.diag(matrix, matrix, matrix)


# A row (i,j,r) denotes the factor [x^i y^j,u]^r in w, in the order shown.
WITNESS = (
    (0, 2, 2), (0, 4, -4), (0, 3, 2), (0, 6, -10),
    (2, 0, 1), (4, 0, -3), (4, 2, 4), (4, 4, -2),
    (3, 0, 3), (3, 3, -2), (6, 0, 18),
)


def check_order_three():
    parameter = multiplication_by_t(t**2-t+1)
    X, Y = (evaluate(m, parameter) for m in (x, y))
    assert X**3 == Y**3 == sp.eye(6)
    assert X * Y == triple(parameter**2) * Y * X
    print("Order-three powers and scalar commutator passed")


def check_witness():
    V = (t**2-1) * (t**2-t+1)
    parameter = multiplication_by_t(V**2)
    a, b, d, reflection = (evaluate(m, parameter) for m in (A, B, C, U))
    X = d * a.inv()
    Y = b * X * b.inv()
    u = comm(X, Y)
    twist = X.inv() * b * X
    W0 = b**-14 * twist**-35 * reflection
    L = a * b**4 * d * b**-4
    D = comm(W0, L)
    identity = sp.eye(24)

    # In Z[t]/V^2 the annihilator of V is (V). Use the scalar-normalized
    # conjugator W for the first congruence. Its commutator is unchanged.
    multiple = triple(evaluate(sp.Matrix([[V]]), parameter))
    W = triple((-parameter)**14) * W0
    assert multiple != sp.zeros(24) and multiple**2 == sp.zeros(24)
    assert multiple * (W - identity) == sp.zeros(24)
    assert multiple * (u - triple(parameter**2)) == sp.zeros(24)
    assert comm(W, L) == D != identity
    word = identity
    for i, j, exponent in WITNESS:
        factor = comm(X**i * Y**j, u)
        assert multiple * (factor - identity) == sp.zeros(24)
        word = word * factor**exponent
    assert word == D
    # Changing the exponent of the first factor by one spoils the witness.
    assert comm(Y**2, u) * word != D
    print(f"Integral witness modulo V^2 passed with {len(WITNESS)} factors")


def check_fourth_roots():
    # Working over Z[i,1/2] checks both fourth roots and every odd prime.
    i = sp.I
    basis = S.subs(t, i)

    def at_i(matrix):
        return (basis.inv() * matrix.subs(t, i) * basis).applyfunc(sp.expand)

    a, b, d, reflection = map(at_i, (A, B, C, U))
    for matrix in (a, b, d):
        assert matrix[:, 2] == I[:, 2]
    X = d * a.inv()
    Y = b * X * b.inv()
    u = comm(X, Y).applyfunc(sp.expand)
    twist = X.inv() * b * X
    L = a * b**4 * d * b**-4
    for matrix, expected in (
        (b, sp.diag(-i, 1)), (twist, sp.diag(1, -i)),
        (reflection, sp.diag(1, -i)), (L, -i * sp.eye(2)),
        (u, -sp.eye(2)), (X*X, -sp.eye(2)), (Y*Y, -sp.eye(2)),
    ):
        equal(matrix[:2, :2], expected)

    D = comm(b**-14 * twist**-35 * reflection, L)
    word = I
    for r, s, exponent in WITNESS:
        word = word * comm(X**r * Y**s, u)**exponent
        word = word.applyfunc(sp.expand)
    for matrix in (D, word, D * word.inv()):
        equal(matrix[:2, :], I[:2, :])
        equal(matrix[:, 2], I[:, 2])
    equal(comm(u, X * u * X.inv()), sp.Matrix([[1, 0, 0], [0, 1, 0], [-4, 4*i, 1]]))
    print("Fourth-root quotient, residual translation and row (-4, 4i) passed")


def check_derivatives():
    # Substitution of t = value + epsilon on the basis 1, epsilon with
    # epsilon^2 = 0 gives the value and derivative in alternating rows.
    basis = sp.Matrix([[-1, 1, 1], [0, 0, 2], [1, 1, 1]])
    assert basis.T * G.subs(t, 1) * basis == 4 * I
    entries = []
    radical = sp.Matrix([1, 0, 1])
    for value in (1, -1):
        parameter = sp.Matrix([[value, 0], [1, value]])
        X, Y = (evaluate(m, parameter) for m in (x, y))
        u = comm(X, Y)
        assert u[::2, ::2] == I
        for h, row in ((X, [0, 1, 0]), (Y, [1, 1, -1])):
            v = comm(h, u)
            assert v[::2, ::2] == I
            if value == -1:
                difference = h[::2, ::2] - I
                assert difference * radical == sp.zeros(3, 1)
                assert difference == radical * difference[0, :]
                assert v[1::2, ::2] == 6 * radical * sp.Matrix([row])
            else:
                assert h[::2, ::2]**2 == I
            for generator in (X, Y):
                word = comm(generator, v)
                assert word[::2, ::2] == I
                derivative = word[1::2, ::2]
                if value == -1:
                    assert derivative == sp.zeros(3)
                else:
                    matrix = basis.inv() * derivative * basis
                    assert matrix == matrix.T and matrix.diagonal().is_zero_matrix
                    entries.append(sp.Matrix([matrix[0, 1], matrix[0, 2], matrix[1, 2]]))
    assert sp.Matrix.hstack(*entries) == 8 * sp.Matrix([
        [0, 0, 0, 1],
        [-1, 0, 0, 0],
        [1, 1, 1, 1],
    ])
    invariants = smith(entries)
    assert invariants == [8, 8, 8]
    print(f"Radical derivatives at -1 passed, Smith entries at 1 are {invariants}")


def check_combined_lattice():
    # Denote (t+1)^2 * rho by F. Each coefficient of (word-I)/P,
    # where P = F/t^2, is computed modulo F from the word modulo F^2.
    F = (t+1)**2 * (t**2-t+1)
    parameter = multiplication_by_t(F**2)
    mult_F = evaluate(sp.Matrix([[F]]), parameter)
    assert mult_F**2 == sp.zeros(8)
    a, b, d = (evaluate(m, parameter) for m in (A, B, C))
    X = d * a.inv()
    Y = b * X * b.inv()
    u = comm(X, Y)

    # Multiplication by F embeds Z[t]/F into Z[t]/F^2. The first four
    # coefficient rows give a triangular system with unit diagonal.
    include = sp.eye(8)[:, :4]
    embed = triple(mult_F * include)
    divide = triple(mult_F[:4, :4].inv() * include.T)
    assert divide * embed == sp.eye(12)

    def coefficient(word):
        target = triple(parameter**2) * (word - sp.eye(24)) * triple(include)
        result = divide * target
        assert embed * result == target
        return result

    seeds = [comm(g**2, comm(h**2, u)) for g, h in product((X, Y), repeat=2)]
    conjugators = (sp.eye(24), a, b, a*a, a*b, b*a, b*b)
    layers = [coefficient(l * word * l.inv()) for l in conjugators for word in seeds]
    brackets = [D * E - E * D for D, E in combinations(layers, 2)]
    assert len(layers) == 28 and len(brackets) == 378

    # Modulo rho = t^2-t+1, the last two basis elements become t-1 and -1.
    project = triple(sp.Matrix([[1, 0, -1, -1], [0, 1, 1, 0]]))
    for matrices, expected in (
        (layers, [1]*8 + [4]*2 + [16]*5 + [32]),
        (brackets, [1]*8 + [128]*5 + [512]*2 + [1024]),
    ):
        # The column for 1 in each of the three input blocks records all
        # nine entries of the matrix of Laurent polynomials modulo F.
        columns = [m[:, ::4] for m in matrices]
        invariants = smith(columns)
        projected = smith(project * column for column in columns)
        assert invariants == expected
        assert projected == [1]*8
        print(f"Smith entries for {len(matrices)} columns are {invariants}")
        print(f"Projection modulo rho gives {projected}")


# A capital prefix denotes a commutator with the square of that generator
# on the left. A lower-case prefix uses the generator itself. The final
# letters v,w stand for [x,u],[y,u], with u = [x,y].
DYADIC_ROWS = (
    (("Av", "10010010"), ("Aw", "00111000"), ("Bv", "00110101"), ("Cw", "10011011"),
     ("Ayw", "00000010"), ("Bxv", "00000001"), ("Bxw", "01010000"), ("Cxw", "10000010")),
    (("AABv", "00000010"), ("ABAw", "00001000"), ("ACBv", "10010000"), ("BAAw", "00000001"),
     ("BABv", "00000101"), ("BCBv", "01010101"), ("CBAv", "00010010"), ("CBAw", "00101001")),
)


def check_dyadic_layers():
    g0 = 1+t+t**2
    d = (1+t) * (1+t**2) / g0
    O = I.copy()
    O[:, 2] = sp.Matrix([1, 1+t, g0]) / g0
    J = G[:2, :2]
    equal(star(O) * G * O, sp.diag(J, d))
    zero(J.det() - g0)
    zero(d.subs(t, 1/t) - d/t)

    # For level n = 1,2 we need coefficients through degree 2n+5.
    # Work on the basis 1,s,...,s^9 of F_2[s]/s^10 with t = 1+s.
    one = sp.eye(10)
    shift = sp.zeros(10)
    shift[1:, :-1] = sp.eye(9)
    parameter = one + shift

    def mod2(m):
        return evaluate(m, parameter) % 2

    def bracket(m, n):
        return (m * n * m.inv_mod(2) * n.inv_mod(2)) % 2

    a, b, c0 = map(mod2, (A, B, C))
    X = c0 * a.inv_mod(2) % 2
    Y = b * X * b.inv_mod(2) % 2
    u = bracket(X, Y)
    letters = dict(A=a**2, B=b**2, C=c0**2, x=X, y=Y)
    seeds = dict(v=bracket(X, u), w=bracket(Y, u))
    mult_g = (one + parameter + parameter**2) % 2
    basis = sp.eye(30)
    basis[:10, 20:] = mult_g.inv_mod(2)
    basis[10:20, 20:] = (one + parameter) * mult_g.inv_mod(2) % 2
    left = basis.inv_mod(2)
    right = sp.diag(mod2(J).inv_mod(2), one)

    def coordinates(name, n):
        word = seeds[name[-1]]
        for op in name[-2::-1]:
            word = bracket(letters[op], word)

        # Remove J on the right, and multiply by t^n. Read the resulting
        # three columns on the constant polynomial 1 in each input block.
        h = left * (word - sp.eye(30)) * basis * right * triple(parameter**n)
        h = h[:, ::10] % 2
        upper = sp.diag(mult_g, mult_g) * h[:20, :] % 2
        lower = h[20:, :2]
        corner = mult_g * h[20:, 2] % 2

        # In characteristic two, 1+t = s and (1+t)d = s^4/g0. Cancel
        # the factors by shifting coefficients, without inverting s.
        k = 2*n + 4
        assert upper[:k, :].is_zero_matrix and upper[10:10+k, :].is_zero_matrix
        assert lower[:k-3, :].is_zero_matrix and corner[:k, :].is_zero_matrix
        U0 = upper[[k, k+10], :2]
        U1 = upper[[k+1, k+11], :2]
        R0, R1 = lower[k-3, :], lower[k-2, :]

        # Verify the remaining normalized entries in both degrees as well.
        assert U0.diagonal().is_zero_matrix and U0 == U0.T
        assert U1 == (U1.T + U0.T) % 2
        assert upper[[k, k+10], 2] == R0.T
        assert upper[[k+1, k+11], 2] == R1.T
        J0, J1 = J.subs(t, 1), J.diff(t)
        assert corner[k] == (U0 * J0).trace() % 2
        assert corner[k+1] == (U1 * J0 + U0 * J1).trace() % 2
        return [U1[0, 0], U1[1, 1], U0[0, 1], U1[0, 1], *R0, *R1]

    # Work the Av -> CBAv example separately using the two divided
    # commutator maps on coefficients with vanishing constant terms.
    flip = sp.Matrix([[0, 1], [1, 0]])
    U1, R1 = sp.Matrix([[1, 1], [1, 0]]), sp.Matrix([[1, 0]])
    assert coordinates("Av", 1) == [1, 0, 0, 1, 0, 0, 1, 0]
    for j, target in [(1, [0, 1]), (2, [1, 0])]:
        column = O.subs(t, 1).inv().applyfunc(
            lambda z: int(z.p) * pow(int(z.q), -1, 2) % 2)[:, j]
        a0, b0 = column[:2, :], column[2]
        proj = a0 * a0.T
        U1 = (proj * flip * U1 + U1 * flip * proj
              + b0 * (a0 * R1 + R1.T * a0.T)) % 2
        R1 = R1 * flip * proj % 2
        assert U1 == flip and R1 == sp.Matrix([target])
    assert coordinates("CBAv", 2) == [0, 0, 0, 1, 0, 0, 1, 0]

    first = dict(DYADIC_ROWS[0])
    assert all(name[2:] in first for name, _ in DYADIC_ROWS[1])
    for n, table in enumerate(DYADIC_ROWS, 1):
        rows = []
        for name, expected in table:
            row = coordinates(name, n)
            assert "".join(map(str, row)) == expected, name
            rows.append(row)
        assert sp.Matrix(rows).det() % 2 == 1
        # A duplicated row must fail the rank test.
        assert sp.Matrix(rows[:-1] + [rows[0]]).det() == 0
        print(f"Dyadic level {n} has rank eight", *("".join(map(str, row)) for row in rows))


if __name__ == "__main__":
    print(f"Python {python_version()}, SymPy {sp.__version__}")
    check_targets()
    check_reflection()
    check_disk()
    check_order_ten()
    check_triangles()
    check_separation()
    check_spectra()
    check_order_three()
    check_witness()
    check_fourth_roots()
    check_derivatives()
    check_combined_lattice()
    check_dyadic_layers()
    print("All exact checks passed")
