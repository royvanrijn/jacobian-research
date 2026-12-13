"""Finite regressions for the fixed-line sieve. Run with Python 3.12."""
from itertools import product


def check(prime):
    def chi(value):
        residue = pow(value, (prime - 1) // 2, prime)
        return -1 if residue == prime - 1 else residue

    # Projective points represented by (1,s) and (0,1).
    totals = [0] * prime
    counts = [0] * prime
    scalar_errors = nonsquare = 0
    for a, b, c, d in product(range(prime), repeat=4):
        det = (a*d - b*c) % prime
        if not det:
            continue
        fixed = int(b == 0) + sum(
            (c + d*s - s*(a + b*s)) % prime == 0 for s in range(prime)
        )
        sign = chi((a + d)**2 - 4*det)
        totals[det] += fixed - 1
        counts[det] += 1
        if chi(det) == -1:
            nonsquare += 1
            assert fixed in (0, 2) and sign == fixed - 1
        if sign != fixed - 1:
            assert b == c == 0 and a == d and fixed == prime + 1
            scalar_errors += 1
    assert totals == [0] * prime
    assert counts[1:] == [prime * (prime**2 - 1)] * (prime - 1)
    assert scalar_errors == prime - 1 and 2*nonsquare == sum(counts)
    print(prime, sum(counts), nonsquare, scalar_errors)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    for ell in (3, 5, 7, 11, 13):
        check(ell)
