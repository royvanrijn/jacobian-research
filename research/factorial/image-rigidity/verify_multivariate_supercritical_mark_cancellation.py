"""Real-ball proof of the negative-drift parameter comparison (python-flint 0.9.0)."""

from flint import arb, ctx
from flint import fmpq as Q
from flint import fmpq_series as PS

if not __debug__:
    raise RuntimeError("Run without -O")


def mesh():
    x = Q(1, 10000)
    while x * 101 <= 200:
        y = x * Q(101, 100)
        yield arb(x), arb(y)
        x = y


def bounds(i, grid):
    a = Q(i, 500)
    b = a + Q(1, 500)
    upper = arb(1 + b + Q(3, 10) * b**2)
    u = arb((a + b) / 2, (b - a) / 2)
    for k in range(2000):
        y = arb(Q(2 * k + 1, 2000), Q(1, 2000))
        w = y**2 - u
        f = (1 - w) * (Q(3, 10) * (1 + w**2) - Q(7, 10) * w)
        assert f.is_finite()
        upper += (
            Q(1, 500)
            * (arb("0.81") + arb("2.01") * b * Q(k + 1, 1000))
            * max(arb(0), f.upper())
        )
    total = arb("0.5")
    for x, y in grid:
        e = Q(499, 1000) * a * a * x**2 - Q(501, 1000) * b * y**4 + Q(166, 1000) * x**6
        m = Q(59, 100) * x**3
        residual = 1 - m**2 / 2 - m**3 / 3
        assert e.is_finite() and residual.is_finite()
        val = 1 - (-max(arb(0), e.lower())).exp() * max(arb(0), residual.upper())
        total += val * (1 / x - 1 / y)
    lower = arb("0.999") * a + arb("0.79") * total
    return 2 * lower - upper


def check_coefficients(rows, n):
    # Path blocks expanded to first order in the inverse order.
    ctx.cap = n + 2
    z = PS([0, 1])
    one = PS([1])
    g = one
    B = PS([0])
    U = PS([0])
    V = PS([0])
    for a, b in rows:
        d = abs(a - b)
        w = one * a + z * (b - a)
        B += d * d * z / w
        U += (b - a) / w
        V += a * d * d / (w * w)
        if a < b:
            g *= w**d
        else:
            g /= w**d
    power = one
    X = [PS([1], prec=2)]
    for i in range(1, n + 1):
        for a, b in rows:
            d = abs(a - b)
            for t in range(1, d + 1) if b > a else range(d):
                v = PS([], prec=2)
                for h in reversed(range(i)):
                    y = PS([a, (d * h + t) * (1 if b > a else -1)], prec=2)
                    w = X[h] * y + d * v if b > a else (X[h] + d * v) / y
                    v = X[h] if b > a else w
                    X[h] = w
        power *= g
        assert X[0][0] == power[i - 1] / i
        assert X[0][1] == (power * (U + V / (1 - B)))[i - 1] / 2, (
            rows,
            i,
            X[0][1],
            (power * (U + V / (1 - B)))[i - 1] / 2,
        )
        X.insert(0, PS([], prec=2))


def check_samples():
    for r in [
        [(3, 4)] * 2 + [(3, 2)],
        [(9, 10)] * 5 + [(9, 8)] * 4,
        [(5, 6)] * 3 + [(5, 4)] * 2,
        [(1, 2), (4, 5), (5, 4)],
        [(8, 9)] * 4 + [(7, 6)] * 3,
        [(2, 3)] * 2 + [(4, 3)],
        [(7, 10), (12, 10)],
        [(4, 5), (4, 5), (4, 3)],
        [(8, 10), (2, 1)],
        [(11, 12), (30, 31), (2, 1)],
    ]:
        check_coefficients(r, 40)
    print("400 identities passed")


if __name__ == "__main__":
    check_samples()
    ctx.prec = 96
    grid = list(mesh())
    for i in range(165):
        gap = bounds(i, grid)
        assert gap > arb("0.02"), (i, gap)
    print("165 parameter cells,", len(grid), "length intervals, gap > 0.02")
