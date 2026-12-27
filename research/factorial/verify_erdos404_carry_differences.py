"""Exact local checks for ERDOS_404_CARRY_DIFFERENCES.md. No asymptotic inference."""

from fractions import Fraction as F
from math import comb, factorial, prod


def log_bounds(x, terms=24):
    """For x >= 1 use a geometric upper bound on the positive atanh tail."""
    assert x >= 1
    t = F(x - 1, x + 1)
    lo = 2 * sum(t**i / i for i in range(1, 2 * terms, 2))
    return lo, lo + 2 * t**(2 * terms + 1) / ((2 * terms + 1) * (1 - t*t))


def constants():
    lo, hi = log_bounds(2)
    assert (8 * hi + log_bounds(F(257, 256))[1]) / 256 < F(22, 1000)
    assert F(15, 100) * lo > F(22, 1000)
    x, y = F(13, 100), F(1, 2000)
    gx = -x * (1 + log_bounds(F(30, 13))[0])
    gy = -y * (1 + 9 * hi + log_bounds(F(600, 512))[1])
    for s in range(1, 11):
        assert y * hi + (gx - gy) / s < -F(23, 1000)


def apply(f, y):
    return [sum(c * y[i+j] for i, c in enumerate(f))
            for j in range(len(y) + 1 - len(f))]


def carries(y, c):
    return [(c-i)*x + y[i+1] for i, x in enumerate(y[:-1])]


def centered(x, q):
    return (x + q//2) % q - q//2


def differences():
    # Keep common denominator q implicit. Test equality before reduction.
    p, c, t = 257, 1200, 5
    q = p**(t + c//p)
    count = 0
    for N in (p**t, 3*p**(t+1), q):
        for z in (1, 317, q//3):
            assert z % p
            y = [z]
            for j in range(128):
                y.append(centered((N-c+j)*y[-1], q))
            K = carries(y, c)
            assert all((v-N*y[j]) % q == 0 for j, v in enumerate(K))
            for s in range(1, 11):
                for f in ([-1] + [0]*(s-1) + [1], [1]*s + [1]):
                    df = [i*a for i, a in enumerate(f)]
                    v, k = y, K
                    coeff = [1]
                    for i in range(1, 4):
                        w, k = apply(f, v), apply(f, k)
                        assert k == [a - i*b for a, b in
                                     zip(carries(w, c), apply(df, v)[:-1], strict=True)]
                        v = w
                        coeff = [sum(f[l] * coeff[j-l] for l in range(s+1)
                                     if 0 <= j-l < len(coeff)) for j in range(len(coeff)+s)]
                        d = i*s
                        vals = []
                        for j in range(d+1):
                            a = N-c+j
                            val = sum(h*prod(range(a, a+l)) for l, h in enumerate(coeff))
                            assert (y[j]*val-v[j]) % q == 0
                            vals.append(val)
                        assert sum((-1)**(d-j) * comb(d, j) * val
                                   for j, val in enumerate(vals)) == factorial(d)
                        count += 1
    print("Exact shift and monic difference checks", count)


def pulse():
    # Small model with one height maximum, actual weights and all fine orders.
    p, c, h, cut = 257, 1500, 12, 39
    Q = p**25
    N = Q
    for r in range(5):
        for z in (1, 2, 11, 999, 987654321):
            w = 1
            y = []
            for j in range(85):
                if j:
                    w = w * (N-c+j-1) % Q
                if j in (20, cut+1, 64):
                    w += Q // p**(h if j == cut+1 else h-1)
                y.append(centered(w * z * p**r, Q))
            row = carries(y, c)
            divisor = Q // p**(h-r)
            for i in range(15):
                for l in range(15):
                    num = row[cut-l]
                    assert num % divisor == 0
                    if i <= l:
                        assert (num//divisor) % p == (z % p if i == l else 0)
                row = [x - j * row[j] for j, x in enumerate(row[1:])]
    print("Triangular pulse matrices", 25)


def unique():
    # Fixed high-order perturbations disappear in same-prefix comparisons.
    p, q, h, c = 5, 5**7, 3, 22
    candidates = set()
    for b in range(q):
        w = 1
        for j in range(5):
            if j:
                w *= -c+j-1
            if j:
                w = centered(w, q//p**h)
            if 2*(c+1)*abs(centered(w*b, q)) >= q:
                break
        else:
            assert b % p**h not in candidates
            candidates.add(b % p**h)
    assert prod(range(c-3, c+1)) > q
    assert {0, 1, p**h-1} <= candidates
    print("Exhaustive prefix uniqueness over", q, "characters with",
          len(candidates), "surviving prefixes")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    constants()
    differences()
    pulse()
    unique()
