"""Exact finite checks for the two-pair Gaussian angle theorem (standard library)."""

from itertools import product
from math import factorial, isqrt


def require(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def prime(p):
    require(p >= 2 and all(p % i for i in range(2, isqrt(p) + 1)), ("prime", p))


def square_polynomial(m):
    """Nonzero unscaled Hermite squares, coefficients in ascending order."""
    return [
        (-1)**j * (factorial(m) // (2**j * factorial(j) * factorial(m - 2*j)))
        for j in reversed(range(m//2 + 1))
    ]


def evaluate(f, x):
    y = 0
    for value in reversed(f):
        y = y*x + value
    return y


def degree(f):
    return len(f) - 1


def trim(f):
    while f and not f[-1]:
        f.pop()
    return f


def remainder(f, g, p):
    f = trim([a % p for a in f])
    inv = pow(g[-1], -1, p)
    while degree(f) >= degree(g):
        shift = degree(f) - degree(g)
        factor = inv * f[-1]
        for j, a in enumerate(g):
            f[j+shift] = (f[j+shift] - factor*a) % p
        trim(f)
    return f


def multiply(f, g):
    ans = [0] * (len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            ans[i+j] += a*b
    return ans


def splitting_degree(m, p, k):
    """Degree of gcd(f_m, X^(p^k)-X) over F_p."""
    f = [a % p for a in square_polynomial(m)]
    v, x, e = [1], [0, 1], p**k
    while e:
        if e % 2:
            v = remainder(multiply(v, x), f, p)
        x = remainder(multiply(x, x), f, p)
        e //= 2
    v += [0, 0]
    v[1] -= 1
    v = trim([a % p for a in v])
    while v:
        f, v = v, remainder(f, v, p)
    return degree(f)


def check_fields():
    # The counts include every root in the indicated extension, without repeats.
    rows = [(4, 11, [0, 2]), (5, 19, [0, 2]), (6, 191, [0, 0, 3]),
            (7, 71, [0, 0, 3]), (8, 1031, [0, 0, 0, 4]),
            (9, 44383, [1, 1, 4]), (9, 95873, [0, 4])]
    for m, p, counts in rows:
        prime(p)
        for i in range(max(4, m-3), m):
            require(splitting_degree(i, p, 1) == i//2, (m, p, i))
        actual = [splitting_degree(m, p, k) for k in range(1, len(counts)+1)]
        require(actual == counts, (m, p, actual))
    print("Seven splitting and irreducibility tests passed.")


def check_brackets():
    # Endpoints for one scaled square in each row, in hundredths.
    brackets = {4: (135, 137), 5: (36, 38), 6: (183, 185),
                7: (18, 20), 8: (214, 216), 9: (11, 13)}
    for m, interval in brackets.items():
        f = square_polynomial(m)
        a, b = [sum(v*(m*x)**i*100**(degree(f)-i) for i, v in enumerate(f))
                for x in interval]
        require(a*b < 0, ("bracket", m))
    brackets.update({2: (50, 50), 3: (100, 100)})
    for m in range(2, 9):
        x, y = brackets[m], brackets[m+1]
        require(max(x[0]-y[1], y[0]-x[1]) >= 25, ("spacing", m))
    require(8**144 > 10**8 * 7**144, "large gap")
    print("Scaled square brackets and the gap cutoff passed.")


def determinant(matrix, p):
    value = 1
    for i in range(len(matrix)):
        pivot = next((k for k in range(i, len(matrix)) if matrix[k][i] % p), None)
        if pivot is None:
            return 0
        if pivot != i:
            matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
            value = -value
        value = value * matrix[i][i] % p
        inv = pow(matrix[i][i], -1, p)
        for k in range(i+1, len(matrix)):
            scale = matrix[k][i] * inv % p
            matrix[k] = [(a - scale*b) % p for a, b in zip(matrix[k], matrix[i])]
    return value


def sylvester(L, H, p):
    # The rows are the homogeneous multiples of L and H in degree five.
    rows = [[0]*i + L + [0]*(3-i) for i in range(4)]
    rows += [[0]*i + H + [0]*(1-i) for i in range(2)]
    return determinant(rows, p)


def certificate(t, lam, p):
    """Return coefficients of D^2, ND and N^2 of the determinant."""
    indices = sorted(range(4), key=lambda k: lam[k] == 0)
    q = [[0, 0, 0] for _ in range(3)]

    def square(x):
        return [1, 2*x, x*x]

    for i in indices[:3]:
        x = t[i]
        y, z = [t[j] for j in indices[:3] if j != i]
        scale = pow(lam[i]*(x-y)*(x-z), -1, p)
        for k, u in enumerate([y*z, -y-z, 1]):
            for h, v in enumerate(square(x)):
                q[k][h] += u*v*scale
    i = indices[3]
    x = t[i]
    L = [(v-lam[i]*sum(q[k][j]*x**k for k in range(3))) % p
         for j, v in enumerate(square(x))]
    H0 = [v % p for v in multiply(q[1], q[1])]
    H1 = [-4*v % p for v in multiply(q[0], q[2])]
    a = sylvester(L, H0, p)
    c = sylvester(L, H1, p)
    b = sylvester(L, [v+w for v, w in zip(H0, H1)], p) - a - c
    return a, b % p, c


def excluded(p, t, choices):
    # Projective N:D = x:1 for 0 <= x < p, with p encoding 1:0.
    remaining = range(p+1)
    for lam in product(*choices):
        a, b, c = certificate(t, lam, p)
        remaining = [x for x in remaining if (c if x == p else a+b*x+c*x*x) % p == 0]
        if not remaining:
            return True
    return False


def check_angles():
    primes = {2: [1319, 1439], 3: [1123], 4: [1013],
              5: [1013], 6: [1433]}
    total = 0
    for n, tests in primes.items():
        orders = list(range(n, n+4))
        roots = {}
        for p in tests:
            prime(p)
            roots[p] = []
            for m in orders:
                f = square_polynomial(m)
                roots[p].append([x for x in range(1, p) if evaluate(f, m*x) % p == 0])
            require(all(roots[p]), ("missing roots", n, p))
        counts = [0]*len(tests)
        for d in range(1, 144):
            for zero in [None] + [m for m in orders if m % 2]:
                for j, p in enumerate(tests):
                    t = [pow(m, d, p) for m in orders]
                    if len(set(t)) < 4:
                        continue
                    choices = [[0] if m == zero else roots[p][i]
                               for i, m in enumerate(orders)]
                    if excluded(p, t, choices):
                        counts[j] += 1
                        total += 1
                        break
                else:
                    raise ArithmeticError(("unresolved", n, d, zero))
        print("start", n, "exclusions by prime", dict(zip(tests, counts)))
    require(total == 5*143*3, total)
    print(total, "start, gap and zero-pattern cases excluded.")


if __name__ == "__main__":
    check_fields()
    check_brackets()
    check_angles()
