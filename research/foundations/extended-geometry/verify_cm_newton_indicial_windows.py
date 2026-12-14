"""Exact Legendre reparametrization check for the first block. CPython 3.12."""
from fractions import Fraction
from math import comb


def coefficients(stop):
    u = [Fraction(1), Fraction(0)]
    for j in range(stop-1):
        u.append((2*j-1)**2*u[j]/((j+2)*(j+1)))
    w = [-(j+1)*u[j+1]+(4*(j-1)*u[j-1] if j else 0) for j in range(stop)]
    return list(zip(u, w))


def first_block(raw, p):
    def reduce(z):
        return z.numerator*pow(z.denominator, -1, p) % p

    old = [(reduce(u), reduce(w)) for u, w in raw[:p]]
    new = [old[0]]
    # [s^n] (s/(1+s))^j = (-1)^(n-j) binom(n-1,j-1), j>=1.
    for n in range(1, p):
        a = b = 0
        for j in range(1, n+1):
            c = (-1)**(n-j)*comb(n-1, j-1) % p
            a += c*old[j][0]
            b += c*old[j][1]
        new.append((a % p, b % p))
    return old, new


def longest_bad_block(block, p):
    # For each left endpoint, count consecutive rows of rank at most one.
    record = 0
    for start in range(len(block)):
        a = b = 0
        for k in range(start, len(block)):
            u, w = block[k]
            if (a*w-b*u) % p:
                break
            if u or w:
                a, b = u, w
            record = max(record, k-start+1)
    return record


def check():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    raw = coefficients(512)
    failures = 0
    lengths = []
    for p in range(11, 512):
        if any(p % k == 0 for k in range(2, int(p**0.5)+1)):
            continue
        old, new = first_block(raw, p)
        lengths.append(longest_bad_block(new, p))
        if p % 4 == 3:
            failures += 1
            last = (p+3)//2
            assert old[last] != (0, 0)
            assert all(row == (0, 0) for row in old[last+1:])
        if p == 103:
            assert longest_bad_block(new[75:78], p) == 3
    assert (len(lengths), failures, max(lengths)) == (93, 49, 3)
    print("93 primes, 49 failed, maximum transformed deficient length 3.")


if __name__ == "__main__":
    check()
