"""Exact Legendre horizontal minor ranks. Run with CPython 3.12."""
from fractions import Fraction


def horizontal(size):
    # L = -2 - 3t - t^2,  L u' = -w/4,  L w' = -L u + L' w.
    u, w = [Fraction(1)], [Fraction(0)]
    for j in range(size - 1):
        a = u[j - 1] if j else 0
        b = w[j - 1] if j else 0
        c = u[j - 2] if j >= 2 else 0
        u.append((w[j]/4 - 3*j*u[j] - (j-1)*a) / (2*(j+1)))
        w.append((-2*u[j] - 3*a - c + (3-3*j)*w[j] + (3-j)*b) / (2*(j+1)))
    return u, w


def rank(columns, p):
    pivots = {}
    for col in columns:
        for i in range(len(col)):
            if not col[i]:
                continue
            if i not in pivots:
                inv = pow(col[i], -1, p)
                pivots[i] = [x*inv % p for x in col]
                break
            col = [(x-col[i]*y) % p for x, y in zip(col, pivots[i])]
    return len(pivots)


def check(p):
    def reduce(x):
        y = p*x
        return y.numerator * pow(y.denominator, -1, p) % p

    vectors = [[reduce(x) for x in row] for row in horizontal(4*p)]
    m = (p-1)//2
    for n in (m, m+1, p, 2*p):
        size = 2*n
        columns = ([0]*j + v[:size-j] for j in range(n) for v in vectors)
        actual = rank(columns, p)
        expected = min(max(0, size-p), n+m) if p % 4 == 1 else 0
        assert actual == expected, (p, n, actual, expected)
        print(p, n, max(0, size-p), actual)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    for prime in (5, 7, 13, 17, 19, 29, 37, 41):
        check(prime)
