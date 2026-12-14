"""Integer Collatz bills with a prescribed last-step requirement. Python 3."""
from collections import Counter
from fractions import Fraction
from math import lcm
from verify_collatz_integer_budget import transition, initial_threshold


def path(n):
    rows = []
    start = threshold = initial_threshold(n)
    while n > 1:
        assert len(rows) < 4096
        y, nxt, a, b = transition(n, threshold)
        # a/b includes the change of record. p/b removes it.
        p = a*(nxt//threshold)
        rows.append((n, p, a, b, threshold//start))
        threshold = nxt
        n = y
    assert rows[-1][0] == 2
    return rows


def cost(rows, h, record):
    v = h+1
    for _, p, a, b, _ in rows[-2::-1]:
        r = a if record else p
        v = (v*b+r-1)//r
    return v


def forward(rows, v, h, record):
    for _, p, a, b, _ in rows[:-1]:
        v = v*(a if record else p)//b
    return v >= h+1


def deadline(x):
    _, _, a, b = transition(x, 2*x+1)
    return b//(b-a)


def linear(x):
    return (90*x+32)//29


def check_deadlines():
    exceptions = []
    for z in range(2, 1857):
        if z % 2 and deadline(z) != linear(z):
            exceptions.append(z)
        assert len(path(z)) <= min(linear(z), deadline(z))
    assert exceptions == [3, 5, 7, 13, 15, 17, 27, 37, 47, 95, 105, 163]
    print("odd deadline exceptions", exceptions)
    survivors = []
    for z in range(36, 72):
        if z % 4 != 3 or z % 3 == 0:
            continue
        if z % 3 == 2 and ((2*z-1)//3) % 3:
            continue
        survivors.append(z % 36)
    assert survivors == [7, 19, 23, 31]
    print("candidate residues", survivors)


def check_bills():
    counts = {h: Counter() for h in (0, 6, 13, 64)}
    misses = Counter()
    for n in range(2, 8193):
        rows = path(n)
        w = sum(row[4] for row in rows)
        peak = rows[-1][-1]
        for h, freq in counts.items():
            c = cost(rows, h, False)
            C = cost(rows, h, True)
            for record, v in [(False, c), (True, C)]:
                assert forward(rows, v, h, record)
                assert not forward(rows, v-1, h, record)
            D = c-len(rows)-h
            J = C-w-h*peak
            assert J >= D >= 0
            assert (D == 0) == all((len(rows)-i+h)*(b-p) <= b
                                   for i, (_, p, _, b, _) in enumerate(rows[:-1]))
            freq[D] += 1
            misses[h] += J != peak*D
    for h, freq in counts.items():
        print("h", h, "flat excess histogram", sorted(freq.items()),
              "record factorization exceptions", misses[h])
    for n, h, expected in [(128, 0, 0), (128, 13, 1), (896, 13, 2)]:
        rows = path(n)
        c = cost(rows, h, False)
        assert 6*c <= n and c-len(rows)-h == expected
        print("seed", n, "h", h, "cost", c, "excess", expected)
        for j in range(1, 17):
            assert cost(path(n << j), h, False) == c+j


def F(n):
    B = 30*n+1
    return Fraction(B**3-31**3, B**4)


def check_periods():
    slopes = set()
    for n in range(2, 513):
        rows = path(n)
        period = 1
        slope = Fraction(1)
        for _, p, _, b, _ in rows[-2::-1]:
            slope *= Fraction(b, p)
            period = lcm(period, slope.denominator)
        odds = sum(x % 2 for x, *_ in rows)
        assert slope == F(n)*2**(len(rows)-1)/(F(2)*3**odds)
        assert slope not in slopes
        slopes.add(slope)
        for h in (0, 13, 100):
            assert cost(rows, h+period, False)-cost(rows, h, False) == period*slope
    print("distinct exact slopes and certified shifts", len(slopes))


def check_separation():
    for N in (24, 28, 32, 36):
        a, b = 4**N, 3**N
        h = 128*N*(a//b+1)
        labels = []
        for z in range(3*a//(4*b)+1, a//b+1):
            if z % 3 != 1:
                continue
            rows = path(z)
            if len(rows) != 2*N or sum(x % 2 for x, *_ in rows) != N:
                continue
            u = z
            while u < 100*h:
                u *= 2
            lifted = path(u)
            c = cost(lifted, h, False)
            assert 6*c <= u
            d = c-h-len(lifted)
            A = Fraction(a, b*z)/(60*F(2))
            assert 0 <= d <= 2*h and abs(d-h*(A-1)) <= 10*N
            labels.append(d)
        assert len(labels) >= 2
        gap = min(x-y for x, y in zip(labels, labels[1:]))
        assert gap >= 108*N
        print("odd count", N, "h", h, "stable labels", len(labels), "minimum gap", gap)


if __name__ == "__main__":
    check_deadlines()
    check_bills()
    check_periods()
    check_separation()
