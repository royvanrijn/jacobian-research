"""Exact finite checks of the affine identities in COLLATZ_BUDGET_BOUNDARY.md."""
from collections import Counter
from fractions import Fraction
from math import comb


def run(x, steps):
    count = 0
    for _ in range(steps):
        if x % 2:
            count += 1
            x = 3*x + 1
        x //= 2
    return x, count


def check_progression(k, h, r, t):
    deadline = k + h + 3
    starts = [(t << (h+k)) + (a << h) + r for a in range(2**k)]
    arms = [run(x, h+k) for x in starts]
    initial = run(r, h)[1]
    assert Counter(j for _, j in arms) == {
        initial + u: comb(k, u) for u in range(k+1)
    }
    for y, j in arms:
        assert 0 <= y - 3**j*t < 3**j
    classes = [run(x, deadline) for x in starts]
    for i in range(h+1):
        base, q = run(starts[0], i)
        step = 3**q * 2**(h-i)
        later = []
        for a, x in enumerate(starts):
            assert run(x, i) == (base + step*a, q)
            later.append(run(base + step*a, deadline-i))
            assert {b for b in range(a) if later[b] != later[a]} == {
                b for b in range(a) if classes[b] != classes[a]
            }
    return len(starts), len(starts)*(h+1)


def check_comparison(j):
    # Compute r_j by integer comparison, including the endpoint j = 0.
    r = 0
    while 4**(r+1) <= 3**(j+r+1):
        r += 1
    modulus = 4**r

    def pair(t, v, y):
        a, p = run(3**j*t+y, 2*r)
        b = (t+v)*3**(j+r) // modulus
        return a, b, p

    tested = 0
    for t in range(16):
        for v in (Fraction(0), Fraction(1, 3), Fraction(7, 8)):
            for y in (0, 3**j-1):
                a, b, p = pair(t, v, y)
                assert pair(t+7*modulus, v, y) == (
                    a+7*3**(j+p), b+7*3**(j+r), p
                )
                tested += 1
    return tested


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    blocks = arms = dates = 0
    for k in range(1, 6):
        for h in range(k+1):
            for r in range(2**h):
                for t in range(64, 128):
                    n, m = check_progression(k, h, r, t)
                    blocks += 1
                    arms += n
                    dates += m
    comparisons = sum(check_comparison(j) for j in range(9))
    print(f"{blocks} progressions, {arms} arms, {dates} arm dates, "
          f"{comparisons} slope comparisons")


if __name__ == "__main__":
    main()
