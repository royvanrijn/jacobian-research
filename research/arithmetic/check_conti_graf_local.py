"""Level five and the two admissible pairs at (17,14) in CONTI_GRAF_LOCAL.md.

Run with CPython 3.12.3 and python-flint 0.9.0. All input series are
generated below. Precision of each normalized eigenvector is certified.
"""
from itertools import product
from math import inf
from flint import fmpq_mat as Matrix, fmpz_poly as Poly


P = 17
DIGITS = 60
N = 261  # (12 + 9 * 18) * 18 / 12
B = 21   # 14 * 18 / 12


def check(ok, *msg):
    if not ok:
        raise AssertionError(msg)


def v(x):
    if not x:
        return inf
    n = 0
    while x % P == 0:
        n += 1
        x //= P
    return n


def sigma(r, step=1):
    a = [0] * (N + 1)
    for d in range(1, N // step + 1):
        for i in range(d * step, N + 1, d * step):
            a[i] += d**r
    return Poly(a)


def eisenstein(k, step=1):
    return 1 + {2: -24, 4: 240, 6: -504}[k] * sigma(k-1, step)


def basis(s):
    # W_17 eigenvalue -s. The second and third pairs of generators
    # are interchanged by W_17, while the first changes sign.
    A = P*eisenstein(2, P) - eisenstein(2)
    C, D = eisenstein(4), P**2 * eisenstein(4, P)
    F, G = eisenstein(6), P**3 * eisenstein(6, P)
    rows = []
    anchor = None
    for b, c, d, e in product(range(4), range(4), range(3), range(3)):
        a = 7 - 2*(b+c) - 3*(d+e)
        if a < 0:
            continue
        x = (A**a * (C**b * D**c * F**d * G**e
                     - s*(-1)**a * D**b * C**c * G**d * F**e)).truncate(N+1)
        if anchor is None and x[0]:
            anchor = x
        if x[0]:
            x = x*anchor[0] - anchor*x[0]
        check(not x[0], "constant term")
        if Matrix([row[:B] for row in rows] + [[x[i] for i in range(1, B+1)]]).rank() > len(rows):
            rows.append([x[i] for i in range(1, N+1)])
    check(len(rows) == 9+s, "dimension", s, len(rows))
    return Matrix(rows).transpose()


def hecke(M):
    d = M.ncols()
    X = Matrix([[M[i, j] for j in range(d)] for i in range(B)])
    Y = Matrix([[M[2*i-1, j] + (2**13*M[i//2-1, j] if i % 2 == 0 else 0)
                 for j in range(d)] for i in range(1, B+1)])
    A = (X.transpose()*X).solve(X.transpose()*Y)
    check(X*A == Y, "Hecke action")
    f = A.charpoly()
    check(all(t.denominator == 1 for t in f.coeffs()), "integral polynomial")
    return A, Poly([int(t) for t in f.coeffs()])


def roots(f):
    df = f.derivative()
    data = {}
    for x in range(P**2):
        w = v(df(x))
        if w > 1 or v(f(x)) <= 2*w or v(f(x))-w < 2:
            continue
        seed = x
        # The strict Hensel test gives a root at precision v(f(x))-w.
        for m in range(2, DIGITS):
            check(v(f(x)) >= m+w and v(df(x)) == w, "lifting")
            x += P**m * ((-int(f(x))//P**(m+w) * pow(int(df(x))//P**w, -1, P)) % P)
        check(x % P**2 == seed and v(f(x)) >= DIGITS+w and v(df(x)) == w, "root")
        data[seed] = x
    check(len(data) == f.degree(), "splitting")
    return data


def vector(M, A, f, x):
    # Matrix of Fourier columns M * ((f(T)-f(x))/(T-x))(A).
    d = A.ncols()
    I = Matrix([[int(i == j) for j in range(d)] for i in range(d)])
    R, b = I, 1
    for i in range(d-1, 0, -1):
        b = x*b + f[i]
        R = A*R + I*b
    den = int(A.numer_denom()[1])**(d-1)
    H = (M*R)*den
    check(all(t.denominator == 1 for t in H.entries()), "denominator")
    j = min(range(d), key=lambda j: v(int(H[0, j])))
    y = [int(H[i, j]) for i in range(N)]
    r = v(y[0])
    check(r+7 <= DIGITS and min(map(v, y)) == r, "normalization", r)
    inv = pow(y[0]//P**r, -1, P**7)
    a = [0] + [(t//P**r * inv) % P**7 for t in y]
    check(a[1] == 1 and a[2] == x % P**7, "T2")
    return a


def targets():
    # Key = (a_2, a_3) mod 17. Value = (theta exponent, initial weight, q-series).
    E4, E6 = eisenstein(4), eisenstein(6)
    delta = ((E4**3-E6**2)//1728).truncate(N+1)
    D16, D18 = delta*E4, delta*E6
    check([f[P] % P for f in (delta, D16, D18)] == [10, 7, 1], "ordinary")
    return {
        (1, 7): (1, 12, sigma(11)), (12, 16): (2, 10, sigma(9)),
        (12, 1): (3, 8, sigma(7)), (1, 10): (4, 6, sigma(5)),
        (16, 4): (5, 4, sigma(3)), (5, 9): (6, 18, sigma(17)),
        (3, 8): (1, 12, delta), (3, 9): (9, 12, delta),
        (6, 11): (7, 16, D16), (4, 0): (6, 18, D18),
    }


def level_five():
    a = 5*eisenstein(2, 5)-eisenstein(2)
    num = 26*a**2 - 16*(eisenstein(4)+25*eisenstein(4, 5))
    check(num.truncate(7) == 1152*Poly([0, 1, -4, 2, 8, -5, -8]), "level five")
    series = sigma(5)
    check(all((num[i]-1152*i*series[i]) % 5 == 0 for i in range(7)), "theta G6")
    print("Weight four at five matches theta G6 through the weight-12 bound")


def run():
    level_five()
    table = targets()
    lines = {}
    for s in (-1, 1):
        M = basis(s)
        A, f = hecke(M)
        print(f"U sign {s:+}, T2 polynomial {f}")
        seen = set()
        for x in roots(f).values():
            a = vector(M, A, f, x)
            key = (a[2] % P, a[3] % P)
            check(key not in seen and key in table, "label", key)
            seen.add(key)
            j, w, series = table[key]
            weight = w+18*j
            bound = weight*18//12
            check(weight >= 14 and (weight-14) % 16 == 0 and bound <= N, "weight")
            for n in range(1, bound+1):
                check((a[n] - n**j * series[n]) % P == 0, "twist", key, n)
            check(a[P] == s*P**6 % P**7, "U sign")
            lines[s, key] = a
        expected = set(table) if s == 1 else set(table)-{(4, 0), (5, 9)}
        check(seen == expected, "coverage")
        print("Residual classes", sorted(seen))
    for key in [(1, 7), (3, 8)]:
        a, b = lines[-1, key], lines[1, key]
        check(min(v(a[n]-b[n]) for n in range(1, B+1)) == v(a[2]-b[2]) == 6,
              "congruence", key)
        print(key, "a2 (-,+) mod 17^7", a[2], b[2], "exact depth 6")


if __name__ == "__main__":
    run()
