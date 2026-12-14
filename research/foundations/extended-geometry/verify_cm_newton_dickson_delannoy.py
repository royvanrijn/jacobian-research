"""Exact finite checks of the Dickson and central Delannoy formulas."""
from math import comb, isqrt

LABELS = (1, 3, 5)


def primes(bound):
    sieve = bytearray([1]) * (bound + 1)
    for k in range(2, isqrt(bound) + 1):
        if sieve[k]:
            sieve[k*k::k] = bytes(1 + (bound - k*k)//k)
    return [p for p in range(3, bound + 1, 2) if sieve[p]]


def delannoy(indices):
    # Differentiate (1 - 6t + t^2)^(-1/2). Divide in Z before reducing.
    result = {0: 1, 1: 3}
    a, b = 1, 3
    for n in range(2, max(indices) + 1):
        a, b = b, (3*(2*n-1)*b - (n-1)*a) // n
        if n in indices:
            result[n] = b
    return result


def quotient_cartier(p):
    # Work directly on Y^2 = d_7(X) - 6, without the genus-seven cover.
    f = [(0, -6), (1, -7), (3, 14), (5, -7), (7, 1)]
    poly = [1]
    for _ in range((p-1)//2):
        out = [0] * (len(poly) + 7)
        for k, c in f:
            for j, a in enumerate(poly):
                out[j+k] = (out[j+k] + c*a) % p
        poly = out
    poly.extend([0] * (3*p - len(poly)))  # The X^8 coefficient at p=3 is zero.
    # Basis polynomials X^2 - 1, X, 1 in label order.
    columns = []
    for v in ((-1, 0, 1), (0, 1, 0), (1, 0, 0)):
        a, b, c = (sum(poly[h*p-j]*x for j, x in enumerate(v, 1))
                   for h in range(1, 4))
        columns.append((c % p, b % p, (a+c) % p))
    return list(zip(*columns))


def check_cartier(ps, D):
    for p in ps:
        if p == 7:
            continue
        B = power = quotient_cartier(p)
        for s in ((1, 2, 3) if p <= 31 else (1,)):
            for r, row in zip(LABELS, power):
                k, t = divmod(r*p**s, 14)
                expected = tuple((D[k] if t == j else -D[k] if t == 14-j else 0) % p
                                 for j in LABELS)
                assert row == expected, (p, s, r, row, expected)
            power = [tuple(sum(a*b for a, b in zip(row, col)) % p
                           for col in zip(*B)) for row in power]


def check_digits(ps, D):
    # Lattice recursion with free movement along both axes.
    row = [1] * (max(ps) + 1)
    for i in range(1, len(row)):
        prev = row
        row = [1]
        for j in range(1, len(prev)):
            row.append(row[-1] + prev[j] + prev[j-1])
        assert row[i] == D[i]

    pairs = 0
    for p in ps:
        deriv = {a: sum(j*comb(a, j)**2 * 2**(j-1) for j in range(1, a+1)) % p
                 for a in range(p) if D[a] % p == 0}
        for a, da in deriv.items():
            assert da != 0 and deriv[p-1-a] == da
            for b, db in deriv.items():
                assert (da*D[a+p*b] + p*db) % (p*p) == 0
                pairs += 1
    assert pairs == 115
    print(pairs, "ordered pairs of marked digits checked")
    # Two runs separated by a unit, then distinct noncomplementary digits.
    assert (D[1 + 3 + 2*3**2 + 3**3 + 3**4] - 9*D[2]) % 27 == 0
    assert (D[1 + 2*13 + 10*13**2 + 13**3] + 13*D[1]**2) % 13**2 == 0
    assert (D[7 + 12*31 + 31**2] - D[7 + 12*31]*D[1]) % 31**2 == 0


def check_examples(ps, D):
    interval = [p for p in ps if 45442 <= p <= 127223 and p % 7 in (1, 6)]
    failed = [(p, r) for p in interval for r in LABELS if D[r*p//14] % p == 0]
    assert len(interval) == 2409 and failed == [(127189, 1)]
    print(len(interval), "split primes, failures", failed)
    for p, expected in [(13, [1, 0, 9]), (127189, [0, 66296, 60552]), (89, [0, 68, 55])]:
        assert p in ps and [D[r*p//14] % p for r in LABELS] == expected
    for s in range(1, 6):
        m, odd = divmod(s, 2)
        n = 3*13**s//14
        lead = (-13)**m * (13*(1-10*m) if odd else 1)
        assert (D[n] - lead) % 13**(m+1+odd) == 0
        print("13, label 3, s =", s, "index", n, "residue", D[n] % 13**(m+1+odd))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    ps = primes(127223)
    small = [p for p in ps if p <= 109]
    digits = delannoy(set(range(110)))
    indices = set(digits) | {1 + 3 + 2*3**2 + 3**3 + 3**4, 1 + 2*13 + 10*13**2 + 13**3,
                             7 + 12*31 + 31**2}
    for p in small:
        zeros = [a for a in range(p) if digits[a] % p == 0]
        indices.update(a+p*b for a in zeros for b in zeros)
        if p <= 31:
            indices.update(r*p**s//14 for s in (2, 3) for r in LABELS)
    indices.update(r*p//14 for r in LABELS for p in ps if p >= 45442 and p % 7 in (1, 6))
    indices.update(3*13**s//14 for s in range(1, 6))
    D = delannoy(indices)
    check_digits(small, D)
    check_cartier(small, D)
    check_examples(ps, D)
