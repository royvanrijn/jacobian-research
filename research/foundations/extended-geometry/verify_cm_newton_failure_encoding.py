"""Finite Dickson failure sets by exact coefficient GCDs, standard library."""
from math import gcd, isqrt, prod


def pair_gcd(n, r):
    # C_j = 28^j j! u_j. Exit with C_n, C_(n+1).
    a, b = 1, 0
    for j in range(n):
        a, b = b, -42*j*b-2*(14*j-r)*(14*j-14+r)*a
    return gcd(a, b)


def split_primes(n):
    sieve = bytearray([1])*(n+1)
    for k in range(2, isqrt(n)+1):
        if sieve[k]:
            sieve[k*k::k] = bytes(1+(n-k*k)//k)
    return [p for p in range(19, n+1) if sieve[p] and p % 14 in (1, 13)]


def interval(n, labels):
    end = 14*(n-3)//max(labels)
    ps = [p for p in split_primes(end) if p > n+1]
    modulus = prod(ps)
    encoded = [gcd(modulus, pair_gcd(n, r)) for r in labels]
    print(n+2, end, len(ps), encoded)
    return len(ps), encoded


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    assert interval(9100, (1,)) == (3611, [127189])
    assert interval(45440, (1, 3, 5)) == (2409, [127189, 1, 1])
