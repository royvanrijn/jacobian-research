"""Check equal-ratio pairs by enumeration and four local multiplier ranks."""

from collections import Counter
from math import gcd, isqrt

from mpmath import mp

RANK = 10**6
SUPPORTS = {1: (), 2: (2,), 6: (2, 3), 30: (2, 3, 5)}
# The last three columns are in millionths.
EXPECTED = {
    1: (215523459072, 2154035, 2153981, 2154038),
    2: (135552789842, 2716100, 2716016, 2716091),
    6: (77546766528, 3591023, 3590917, 3591028),
    30: (44024049520, 4766011, 4765884, 4766060),
}


def scales(d):
    # h_d(e) >= e^3 / d^2, so the sieve covers every term up to RANK^2.
    limit = 1
    while (limit+1)**3 <= (RANK*d)**2:
        limit += 1
    free = bytearray([1]) * (limit+1)
    for i in range(2, isqrt(limit)+1):
        for j in range(i*i, limit+1, i*i):
            free[j] = 0
    return [e**3 // gcd(e, d)**2 for e in range(1, limit+1) if free[e]]


def multiplier(d):
    h = scales(d)

    def count(n):
        return sum(isqrt(n // v) for v in h if v <= n)

    lo, hi = 0, RANK**2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if count(mid) < RANK:
            lo = mid
        else:
            hi = mid
    if (count(lo), count(hi)) != (RANK-1, RANK):
        raise AssertionError((d, lo, hi))
    return hi


def row(d, m, precision):
    with mp.workdps(precision):
        def factor(s):
            return mp.fprod((1+p**(-s))/(1+p**(-3*s)) for p in SUPPORTS[d])

        k = mp.zeta(mp.mpf(3)/2)/mp.zeta(3)*factor(mp.mpf(1)/2)
        ell = mp.zeta(mp.mpf(2)/3)/mp.zeta(2)*factor(mp.mpf(1)/3)
        t = 1/mp.cbrt(RANK)
        two = k + t*ell*mp.cbrt(k)
        three = two + t*t*ell**2/(3*mp.cbrt(k))
        return tuple(int(mp.nint(x*10**6)) for x in (RANK/mp.sqrt(m), two, three))


def equal_ratio_pairs():
    """Exclude exactly the multiples of p that are not multiples of p squared."""
    limit = 10**6
    primes = bytearray([1]) * (limit + 1)
    full = bytearray([1]) * (limit + 1)
    full[0] = 0
    for p in range(2, limit + 1):
        if not primes[p]:
            continue
        for n in range(p, limit + 1, p):
            primes[n] = 0
            if (n // p) % p:
                full[n] = 0
    entries = [n for n, ok in enumerate(full) if ok]
    counts = Counter()
    distinct = 0
    for c in entries:
        for a in entries:
            if a >= c:
                break
            if full[c-a]:
                g = gcd(a, c)
                z = (a // g, c // g)
                distinct += 2 * counts[z]  # Both orders with each earlier triple.
                counts[z] += 1
    triples = sum(counts.values())
    pairs = sum(m*m for m in counts.values())
    totals = (len(entries), triples, len(counts), pairs, distinct)
    if pairs != distinct + triples or totals != (2027, 30105, 4279, 3740275, 3710170):
        raise AssertionError(totals)
    print(f"X={limit}: entries, triples, ratios, ordered pairs, distinct ordered pairs")
    print(totals)


def main():
    equal_ratio_pairs()
    print("d  m  r/sqrt(m)  two terms  three terms")
    for d in SUPPORTS:
        m = multiplier(d)
        values = row(d, m, 50)
        if values != row(d, m, 90) or (m, *values) != EXPECTED[d]:
            raise AssertionError((d, m, values))
        print(d, m, *(f"{v//10**6}.{v%10**6:06d}" for v in values))


if __name__ == "__main__":
    main()
