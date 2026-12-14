"""Two exact RM fibers modulo primes, Taylor windows and a density constant."""
from fractions import Fraction as Q
from math import isqrt


def is_prime(p):
    return p > 1 and all(p % d for d in range(2, isqrt(p) + 1))


def degree(p, r):
    # First zero of (14 j + r)(14 j + 14 - r).
    a = r * pow(14, -1, p) % p
    return min((-a) % p, (a-1) % p)


def cartier(p, m, j, h):
    # [x^(hp-j)] (x(x^14 - 6x^7 + 1))^m, by multinomial expansion.
    k, rem = divmod(h*p-j-m, 7)
    if rem or not 0 <= k <= 2*m:
        return 0
    k = min(k, 2*m-k)
    fac = [1]
    for i in range(1, m+1):
        fac.append(i*fac[-1] % p)
    coeff = 0
    for b in range(k//2+1):
        a = k-2*b
        denom = fac[a]*fac[b]*fac[m-a-b] % p
        coeff += pow(-6, a, p)*pow(denom, -1, p)
    return coeff*fac[m] % p


def hasse(p, r):
    k = degree(p, r)
    c = total = 1
    for j in range(k):
        c = c*2*(j-k)*(j+k+1)*pow((j+1)**2, -1, p) % p
        total += c
    return total % p


def check_fiber(p, expected):
    assert is_prime(p) and p % 14 == 13
    for r, value in zip((1, 3, 5), expected):
        i = (7-r)//2
        k = degree(p, r)
        assert k == (p+1)*r//14-1
        assert hasse(p, r) == value
        for sign in (-1, 1):
            j = 4+sign*i
            h = 4-sign*i
            assert all((l*p-j-(p-1)//2) % 7 for l in range(1, 8) if l != h)
            assert cartier(p, (p-1)//2, j, h) == value
    assert expected.count(0) == 1
    print(p, expected)


def taylor_mod(p, r, length):
    mod = p*p
    q = r*(14-r)*pow(196, -1, mod) % mod
    u = [1, 0]
    for j in range(length-2):
        numerator = (j*(j-1)+q)*u[j]+3*j*(j+1)*u[j+1]
        u.append(numerator*pow(-2*(j+1)*(j+2), -1, mod) % mod)
    return u


def check_termination():
    p = 127189
    k = degree(p, 1)
    u = taylor_mod(p, 1, p)
    assert k == 9084 and u[k+1] % p
    assert all(x % p == 0 for x in u[k+2:])
    assert all(a or b for a, b in zip(u[k+2:], u[k+3:]))
    print("Last unit index", k+1, "and valuation-one pairs through", p-1)


def check_nonsplit():
    # Test the allowed pole positions on rational coefficients, with no
    # reduction of intermediate values modulo p.
    q = Q(13, 196)
    u = [Q(1), Q(0)]
    for j in range(399):
        u.append(((j*(j-1)+q)*u[j]+3*j*(j+1)*u[j+1])/(-2*(j+1)*(j+2)))
    tested = 0
    for p in range(23, 400):
        if not is_prime(p) or p % 14 in (1, 13):
            continue
        k = degree(p, 1)
        for n, val in enumerate(u):
            if val.denominator % p == 0:
                tested += 1
                assert val.denominator % (p*p) != 0
                assert n >= p and n % p <= k+1
    assert tested
    print(tested, "nonsplit denominator occurrences checked")


def log_upper(x):
    y = Q(x-1, x+1)
    return 2*(sum(y**(2*i+1)/(2*i+1) for i in range(64))
              + y**129/(129*(1-y*y)))


def cost():
    def upper(r):
        a = Q(r, 14)
        return sum(a/j/(j+a) for j in range(1, 1001))+a/1000
    c = Q(5, 2)*log_upper(2)+Q(7, 6)*log_upper(7)+(upper(3)+upper(5))/3
    assert c < Q(42622, 10000)
    assert (13-3*c)/14 > Q(1525, 100000)
    print("Cost upper bound", float(c), "density lower bound", float((13-3*c)/14))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check_fiber(13, [1, 0, 9])
    check_fiber(127189, [0, 66296, 60552])
    assert 13*127189 > (4*13)**3
    check_termination()
    check_nonsplit()
    cost()
