"""Integer bounds on the Collatz parity-word partition function."""
from fractions import Fraction as Q
from math import factorial


def ceildiv(n, d):
    return (n+d-1)//d


def exp_down(x, grid):
    y = sum(x**i/factorial(i) for i in range(24))
    return int(grid*y)


def exp_up(x, grid, degree):
    # x is an integer upper bound in units of 1/grid. Start with
    # twice the last Taylor term and evaluate backwards, rounding up.
    assert 0 <= x <= 5*grid and degree >= 10
    v = 2*grid
    for i in range(degree, 0, -1):
        v = grid + ceildiv(v*x, i*grid)
    return v


def phases(length, sign):
    # r_j = 3^{-frac(j*log_3 2)} = n/d. Keep the ratio exact.
    n = d = 1
    for _ in range(length+1):
        assert n <= d < 3*n
        yield n, d
        if sign == 1:
            d *= 2
            if 3*n <= d:
                n *= 3
        else:
            n *= 2
            if n > d:
                d *= 3


def weights(n, d, t, grid, cap, degree):
    top = n*t.numerator*grid
    den = d*t.denominator
    row = []
    for _ in range(cap+1):
        row.append(exp_up(ceildiv(top, den), grid, degree))
        den *= 3
    return row


def original():
    length, grid = 400, 10**18
    t, pressure = Q(9, 5), Q(1263, 1000)
    table = {}
    for sign in (-1, 1):
        for j, (n, d) in enumerate(phases(length, sign)):
            table[sign*j] = (2*n > d, weights(n, d, t, grid, length, 25))
    best = (0, -1)
    for start in range(length+1):
        v = [grid]
        for m in range(1, length+1):
            down, weight = table[start-length+m]
            if down:
                sums = [v[0]] + [x+y for x, y in zip(v, v[1:])] + [2*v[-1]]
            else:
                sums = [x+y for x, y in zip(v, v[1:])] + [2*v[-1]]*2
            v = [ceildiv(c*w, grid) for c, w in zip(sums, weight)]
        best = max(best, (max(v), start))
    val, phase = best
    assert phase == 19
    assert val*grid**(length-1) <= exp_down(pressure, grid)**length
    print("400 steps, maximizing threshold index", phase, "pressure <=", pressure)

def split_bound(length, cap, t, pressure, audit=False):
    grid = 10**17
    divisor = exp_down(pressure, grid)
    # Suffixes M_0 M_{-1} ... M_{1-i}. Bound the matrix norm by
    # the sum of all entries, propagating a row on the left.
    row = [grid]*(cap+1)
    suffix = [grid]
    for n, d in phases(length-1, -1):
        w = weights(n, d, t, grid, cap, 36)
        z = [x*y for x, y in zip(row, w)]
        if 2*n > d:
            raw = [x+y for x, y in zip(z, z[1:])] + [2*z[-1]]
        else:
            raw = [z[0]] + [x+y for x, y in zip(z, z[1:])]
            raw[-1] += z[-1]
        row = [ceildiv(c, divisor) for c in raw]
        suffix.append(sum(row))
    # Prefixes M_j ... M_1. Propagate a column of row sums.
    v = [grid]*(cap+1)
    peak = (grid*suffix[-1], 0)
    for j, (n, d) in enumerate(phases(length, 1)):
        if j:
            w = weights(n, d, t, grid, cap, 36)
            if 2*n > d:
                raw = [v[0]] + [x+y for x, y in zip(v, v[1:])]
                raw[-1] += v[-1]
            else:
                raw = [x+y for x, y in zip(v, v[1:])] + [2*v[-1]]
            v = [ceildiv(x*y, divisor) for x, y in zip(w, raw)]
        if audit:
            # Enumerate the uncapped levels from the actual phases.
            exact = [Q(1)]*(2*length+1)
            for m in range(1, length+1):
                i = j-length+m
                n0, d0 = list(phases(abs(i), 1 if i >= 0 else -1))[-1]
                vec = []
                for k in range(2*length-m+1):
                    low = k - int(2*n0 > d0)
                    value = sum(exact[child]
                                for child in (low, low+1) if child >= 0)
                    w0 = weights(n0, d0, t, grid, k, 36)[-1]
                    vec.append(value*w0/divisor)
                exact = vec
            assert max(exact)*grid**2 <= max(v)*suffix[length-j]
        peak = max(peak, (max(v)*suffix[length-j], j))
    return peak, grid**2

def log_bounds(x):
    z = Q(x-1, x+1)
    lo = 2*sum(z**i/i for i in range(1, 80, 2))
    return lo, lo + 2*z**81/(81*(1-z*z))


def conclusions(t, p, d, loss, ratio):
    l2, u2 = log_bounds(2)
    _, u3 = log_bounds(3)
    assert p > (1+d)*u2
    reward = (p-d*l2)/t
    assert reward*u3/(4*l2) < loss
    assert reward*3*u3/2 < ratio
    print("loss <", loss, "balanced ratio <", ratio)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    original()
    conclusions(Q(9, 5), Q("1.263"), Q(1, 2), Q(".20178"), Q(".83909"))
    for t, p, d, loss, ratio in [
        ("1.86", "1.28926", Q(1, 2), ".200823", ".83520"),
        ("4.20", "2.59010", 1/Q("5.054323765"), ".231420", ".96245")
    ]:
        split_bound(13, 3, Q(t), Q(p), audit=True)
        (peak, phase), bound = split_bound(30000, 7, Q(t), Q(p))
        print("30000 steps", t, "pressure <=", p, "peak index", phase,
              "normalized upper bound", peak, "/", bound)
        assert peak <= bound
        conclusions(Q(t), Q(p), d, Q(loss), Q(ratio))


if __name__ == "__main__":
    main()
