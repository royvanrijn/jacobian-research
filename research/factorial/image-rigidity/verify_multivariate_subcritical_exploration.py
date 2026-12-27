"""Exact second-order expansions for the subcritical exploration, python-flint 0.9.0."""

from math import comb

from flint import fmpq as Q
from flint import fmpq_series as PS

if not __debug__:
    raise RuntimeError("Run without -O")


def slots(rows):
    for a, b in rows:
        d = abs(a - b)
        for t in range(1, d + 1) if b > a else range(d):
            yield a, d, t, b > a


def direct(rows, n, u):
    p = [PS([1], prec=3)]
    logs = []
    for j in range(n + 1):
        v = p[j] / (j + 1)
        for a, d, t, increasing in slots(rows):
            w = d * j + t
            if increasing:
                v = v * (u * a + w)
            else:
                v = v / (u * a - w)
        logs.append((j + 1) * v - sum(x * y for x, y in zip(logs, reversed(p[1:]))))
        p.append(v)
    return p, logs


def explore(rows, n, k, z):
    # The vector index is the number queued besides the current label.
    state = [PS([1], prec=3)] + [PS([], prec=3) for _ in range(k - 1)]
    for j in reversed(range(k)):
        for a, d, t, increasing in slots(rows):
            w = d * j + t
            out = []
            for h, incoming in enumerate(state):
                if increasing:
                    value = incoming * (n * a + (d * h + t) * z) / (n * a + w)
                    if h:
                        value += state[h - 1] * Q(d * (j - h + 1), n * a + w)
                else:
                    # Sum geometric draws, eliminating the self-loop at h.
                    value = incoming * (n * a - w)
                    if h:
                        value += out[h - 1] * (d * (j - h + 1))
                    value = value / (n * a - (d * h + t) * z)
                out.append(value)
            state = out
        yield state[0]
        state = state[1:]


def check(rows, n):
    assert sum(b - a for a, b in rows) == 1
    Y = sum(Q((a - b) ** 2, b) for a, b in rows)
    assert 0 < Y < 1
    z = PS([1, 1], prec=3)
    p, _ = direct(rows, n, n)
    _, logs = direct(rows, n, n / z)
    for k in range(1, n + 2):
        law = list(explore(rows, n, k, z))
        for i, v in enumerate(law, 1):
            target = z * logs[i - 1] * p[k - i] / (k * p[k])
            assert v.prec >= 3 and target.prec >= 3
            assert all(v[h] == target[h] >= 0 for h in range(3))
        total = sum(law)
        assert total[0] == 1
        if n * (1 - Y) ** 3 >= 2400 * Y:
            assert 2 * total[2] < total[1]
        if rows == [(15, 18), (11, 9)] and n == 3 and k == 4:
            assert 2 * total[2] > total[1]
    return n + 1


def constants():
    assert 2400 * Q(995, 1000) ** 3 > 2344
    assert 4 * (517 + 3 * 23) == 2344
    assert 23**2 >= 517
    assert 40 + 3 * (51 + 24 * 3 + 6 * 6) == 517
    for h in range(1, 5):
        assert h**3 + 6 * h**2 + 18 * h + 26 == 51 + 43 * (h - 1) + 24 * comb(
            h - 1, 2
        ) + 6 * comb(h - 1, 3)


if __name__ == "__main__":
    constants()
    count = 0
    for rows in [
        [(4, 5), (4, 5), (4, 3)],
        [(6, 8), (5, 4)],
        [(15, 18), (11, 9)],
        [(1, 2), (4, 5), (5, 4)],
        [(8, 9)] * 4 + [(7, 6)] * 3,
        [(100, 101)],
        [(10000, 10001)] * 2 + [(10000, 9999)],
    ]:
        for n in (1, 3, 7, 14):
            count += check(rows, n)
    print(count, "exact joint laws through second order and all constant checks passed")
