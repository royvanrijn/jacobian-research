"""Exact finite checks for COLLATZ_BALANCE.md. Use Python 3."""
import argparse
from fractions import Fraction
from math import isqrt


def strip(n, p):
    assert n > 0
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return n, e


def encode(x, t, k, m):
    b = 30*x+1
    return Fraction(3**k * (b**3-31**3), 2**t * 5**m * b**4)


def decode(value):
    assert value > 0
    d, _ = strip(value.denominator, 2)
    d, _ = strip(d, 5)
    valid = []
    for fourth in (d, d*31**3, d*31**4):
        b = isqrt(isqrt(fourth))
        if b**4 != fourth or b % 30 != 1 or b <= 31:
            continue
        ratio = value * fourth / (b**3-31**3)
        num, k = strip(ratio.numerator, 3)
        rest, t = strip(ratio.denominator, 2)
        den, m = strip(rest, 5)
        if num == den == 1 and k <= t:
            valid.append(((b-1)//30, t, k, m))
    assert len(valid) == 1
    return valid[0]


def step(value):
    if not value:
        return value
    x, _, _, m = decode(value)
    b = 30*x+1
    if x % 2:
        c = (3*b+29)//2
        ratio = Fraction(3*b, 3*b+29)
    else:
        c = (b+1)//2
        ratio = Fraction(b, b+1)
    h = lambda z: 1-Fraction(31**3, z**3)
    if (c-1)//30 >= 5**(m+1):
        ratio /= 5
    return value * ratio * h(c) / h(b)


def run(start, steps, show=False):
    x = peak = start
    k = m = 0
    while 5**(m+1) <= x:
        m += 1
    value = initial = encode(x, 0, 0, m)
    u0 = value * 5**m
    paid = Fraction(0)
    survival = Fraction(1)
    smallest = None
    seen = set()
    for t in range(steps+1):
        if show:
            print(t, x, value, float(value/initial) if initial else 0)
        if x == 1:
            assert value == 0 and step(value) == 0
            return t
        assert decode(value) == (x, t, k, m)
        assert 5**m <= peak < 5**(m+1)
        if t == steps:
            return t
        u = value * 5**m
        assert survival == Fraction(start*3**k, x*2**t)
        if x % 2:
            survival *= Fraction(3*x, 3*x+1)
            y = (3*x+1)//2
        else:
            y = x//2
        nxt = step(value)
        peak = max(peak, y)
        m += int(peak >= 5**(m+1))
        k += x % 2
        assert nxt == encode(y, t+1, k, m) and 0 <= nxt < value
        loss = u - nxt*5**m
        assert u/(31*x) <= loss <= 3*u/x and value <= 155*loss
        paid += value
        assert paid <= 155*u0
        smallest = min(smallest, loss) if smallest is not None else loss
        if len(seen) == t:
            assert 5*u0 < 8*u and value/155 <= smallest <= 5*value
        seen.add(x)
        x, value = y, nxt


def check():
    count = sum(run(x, 100) for x in range(1, 1025))
    for power in range(1, 9):
        # Exercise arbitrarily high cancellation at the prime 31.
        x = (31**(power+1)-1)//30
        count += run(x, 12)
    for x in (2**127-1, 2**245-1, 2**919-1, 5**120-1, 5**120+1):
        count += run(x, 24)
    assert run(7, 11) == 11
    print("Verified", count, "transitions plus the 11-step example.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", type=int)
    parser.add_argument("--steps", type=int, default=32)
    opts = parser.parse_args()
    if opts.start is None:
        check()
    elif opts.start < 1 or opts.steps < 0:
        parser.error("Use a positive start and a nonnegative step count.")
    else:
        print("step state exact_balance normalized_approximation")
        run(opts.start, opts.steps, show=True)
