"""Integer checks for the sparse phase lemma and first block placements.

Run with Python 3.12 and assertions enabled. No stored mask archives required.
"""
from math import isqrt, prod

P = 257


def valuation_factorial(d):
    result = 0
    while d:
        d //= P
        result += d
    return result


def digits(n):
    """Least exponent a with p**a >= n, n positive."""
    result = 0
    while n > 1:
        n = (n + P - 1) // P
        result += 1
    return result


def cap(j):
    if j <= 18:
        return P * j
    r = 19
    while 4*r <= j:
        r *= 4
    return P ** ((r + 1)//2 + 1)


def allocate(r):
    ell = digits(r)
    if r == 19:
        start, n = 12, 7
    else:
        n = (r + 4*ell - 1)//(4*ell)
        start = n
    stop = start + n
    k = max(1, isqrt(n//ell)//2)
    excluded = set()
    for pos in range(P, stop, P):
        j, a = 1, pos
        while a % P == 0:
            j += 1
            a //= P
        excluded.update(range(pos, min(stop, pos + cap(j)//P)))
    # Alternate offsets at opposite ends to exercise uneven gaps.
    pool = [i*P + (P-1 if i % 2 else 0)
            for i in reversed(range(start, stop)) if i not in excluded]
    assert 50*(n - len(pool)) < n
    chains = [pool[j::2*k] for j in range(2*k)]
    limit = P*stop - 1
    assert valuation_factorial(limit) <= r
    assert len({d//P for seq in chains for d in seq}) == len(pool)
    assert min(map(len, chains)) >= 3
    for ds in chains:
        span = ds[0] - ds[-1]
        assert span > (3*P if r == 19 else n*P//2)
        assert P*start >= P**(ell//2)
        assert (P*start)**2 >= P**ell
        assert span * ell >= 2*(4*r - 1 + valuation_factorial(limit))
    return start, stop, k, excluded, chains


def gaps(ds):
    coeffs = []
    for x, y in zip(ds, ds[1:]):
        b, c = 1, 0
        for d in range(x, y, -1):
            b, c = -d*b, b - d*c
        assert b == (-1)**(x-y)*prod(range(y+1, x+1)) and b*c < 0
        coeffs.append((b, c))
    return coeffs


def replay(ds, r, s):
    """Use local units at the first site. Check all requested phase identities."""
    terms = gaps(ds)
    D = valuation_factorial(ds[0])
    Q = P**(r+D)
    assert D <= r and abs(prod(b for b, c in terms)) >= Q
    B = max(abs(z) for pair in terms for z in pair)
    checks = 0
    for u in (1, 3*P, P**(D+1)):
        N = P**r * u
        # Direct factorial ratios, independent of the two-coefficient recursion.
        ws = [1]
        for (x, y), (b, c) in zip(zip(ds, ds[1:]), terms):
            w = ws[-1]
            for d in range(x, y, -1):
                w = w * ((N-d) % Q) % Q
            assert w == ws[-1]*(b+c*N) % Q
            ws.append(w)
        for t in sorted({s+1, r}):
            q = P**(D+t)
            for a in (1, q//2, (P**t - 1)//2):
                assert a % P
                x = [(a*w + q//2) % q - q//2 for w in ws]
                for d, v in zip(ds, x):
                    e = D-valuation_factorial(d)
                    assert v % P**e == 0 and v % P**(e+1)
                diff = [y-b*v for v, y, (b, c) in zip(x, x[1:], terms)]
                for i, (b, c) in enumerate(terms):
                    assert (diff[i] - c*N*x[i]) % q == 0
                    if i:
                        b0, c0 = terms[i-1]
                        assert (c0*diff[i] - b0*c*diff[i-1]) % q == 0
                assert 8*B**3 * max(map(abs, x)) >= q
                checks += 1
    return checks


def stress(p, r, ds):
    """Exhaust numerator and boundary classes able to fail at the first site."""
    D, n = 0, ds[0]
    while n:
        n //= p
        D += n
    assert ds[0]+1 < p**r and D <= r
    terms = gaps(ds)
    assert abs(prod(b for b, c in terms)) >= p**(r+D)
    B = max(abs(z) for pair in terms for z in pair)
    C = 8*B**3
    count = 0
    for u in range(1, p**D+1):
        N = p**r * u
        ratios = [prod(range(N-x, N-y)) for x, y in zip(ds, ds[1:])]
        for t in range(1, r+1):
            q = p**(t+D)
            # In first-site units the initial phase is a/q. Negation is harmless.
            for a in range(1, (q-1)//C+1):
                if a % p == 0:
                    continue
                count += 1
                v = a
                for mul in ratios:
                    v = v * mul % q
                    if C * min(v, q-v) >= q:
                        break
                else:
                    raise AssertionError((p, r, ds, u, t, a))
    return count


def main():
    assert __debug__
    last, total = 12, 0
    for i in range(9):
        R = 19 * 4**i
        start, stop, k, excluded, chains = allocate(R)
        assert last <= start and stop*P < cap(R)
        last = stop
        g = max(x-y for ds in chains for x, y in zip(ds, ds[1:]))
        print(R, start, stop, k, len(excluded), g)
        if i < 3:
            for r in (R, 4*R-1):
                total += sum(replay(ds, r, R-1) for ds in chains)
    print("phase tests", total)

    # Include tests where the reciprocal denominator alone is too small.
    challenge = 0
    for p, r, d in ((3, 6, 12), (5, 7, 12), (7, 7, 14), (11, 6, 14)):
        ds = list(range(d, -1, -1))
        challenge += stress(p, r, ds)
        challenge += stress(p, r, [x for x in ds if x not in (2, 4, 6)])
    assert challenge == 110019
    print("first-site challenges", challenge)


if __name__ == "__main__":
    main()
